#include "lp_iface/HighsLpBackend.h"
#include "parallel/HighsParallel.h"
#include "mip/HighsLpRelaxation.h"
#include <stdexcept>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace {
void check(bool condition,const std::string& message) {
  if (!condition) throw std::runtime_error(message);
}
class EngineEnvironment {
 public:
  explicit EngineEnvironment(const char* engine) {
    const char* previous=std::getenv("HBS_PIN_NODE_LP_ENGINE");
    had_previous_=previous!=nullptr;
    if (previous) previous_=previous;
    set(engine);
  }
  ~EngineEnvironment() { set(had_previous_ ? previous_.c_str() : nullptr); }
 private:
  static void set(const char* value) {
#ifdef _WIN32
    _putenv_s("HBS_PIN_NODE_LP_ENGINE",value ? value : "");
#else
    if (value) setenv("HBS_PIN_NODE_LP_ENGINE",value,1);
    else unsetenv("HBS_PIN_NODE_LP_ENGINE");
#endif
  }
  bool had_previous_;
  std::string previous_;
};

LpModel smallModel(LpSense sense=LpSense::kMinimize) {
  // min x+2y, x+y>=3, x-y<=2, with a free third variable fixed by a
  // nonzero equality. A redundant ranged row exercises both logical bounds.
  LpModel m;
  m.num_col=4; m.num_row=4; m.sense=sense; m.offset=7;
  m.col_cost={1,2,0,0};
  if (sense==LpSense::kMaximize) for (double& c:m.col_cost) c=-c;
  m.col_lower={0,0,-kLpInf,2}; m.col_upper={10,10,kLpInf,2};
  m.row_lower={3,-kLpInf,4,-5}; m.row_upper={kLpInf,2,4,20};
  m.a_start={0,3,6,7,8}; m.a_index={0,1,3,0,1,3,2,2};
  m.a_value={1,1,2,1,-1,1,1,1};
  return m;
}
void setup(HighsLpBackend& b, const LpModel& model, bool enabled) {
  b.enablePinNodeLp(enabled);
  LpSettings settings; settings.method=LpMethod::kDualSimplex;
  settings.presolve=LpToggle::kOff; settings.threads=LpThreads::kSerial;
  check(b.configure(settings)!=LpReturn::kError,"configure");
  check(b.loadModel(model)!=LpReturn::kError,"load");
}
LpSolveResult solve(HighsLpBackend& b, bool hint=true) {
  LpSolveRequest r; r.method=LpMethod::kDualSimplex;
  r.presolve=LpToggle::kOff;
  if (hint) r.hints=kLpHintNodeResolve|kLpHintBilevelPairTree;
  LpSolveResult result;
  check(b.solve(r,result)!=LpReturn::kError,"solve call");
  return result;
}
void compare(HighsLpBackend& kernel, HighsLpBackend& reference, const char* label) {
  const auto accepted_before=kernel.pinNodeStats().accepted;
  auto a=solve(kernel), b=solve(reference);
  check(a.status==b.status,std::string(label)+": status");
  if (a.status==LpStatus::kOptimal) {
    check(std::abs(a.objective-b.objective)<1e-7*(1+std::abs(b.objective)),std::string(label)+": objective");
    check(a.max_primal_infeasibility<=1e-7,std::string(label)+": primal residual");
    check(a.max_dual_infeasibility<=1e-7,std::string(label)+": dual residual");
    check(kernel.primalValuesValid() && kernel.dualValuesValid(),"valid solution");
    LpBasis basis; kernel.getBasis(basis); check(basis.valid,"valid basis");
    if (kernel.pinNodeStats().accepted>accepted_before && kernel.hasFactorization()) {
      const double* weights=kernel.dualEdgeWeights();
      if (weights) {
        std::vector<double> copy(weights,weights+kernel.numRows()), inverse(kernel.numRows());
        for (int i=0;i<kernel.numRows();++i) {
          check(kernel.basisInverseRowDense(i,inverse.data())==LpReturn::kOk,"verified inverse export");
          double norm=0; for (double v:inverse) norm+=v*v;
          check(std::abs(norm-copy[i])<1e-6*(1+norm),"DSE weights use basis-position order");
        }
        LpSparseVector column;
        for (int j=0;j<kernel.numCols();++j)
          check(kernel.tableauColumn(j,column)==LpReturn::kOk,"verified transformed column export");
      }
    }
  }
}
void scenarios() {
  for (LpSense sense:{LpSense::kMinimize,LpSense::kMaximize}) {
    auto model=smallModel(sense);
    HighsLpBackend kernel, reference;
    setup(kernel,model,true); setup(reference,model,false);
    compare(kernel,reference,"bootstrap");
    compare(kernel,reference,"seed and zero pivot");
    check(kernel.pinNodeStats().accepted>0,"kernel gate actually fired");
    const auto seeds_before_reconfigure=kernel.pinNodeStats().seeds;
    LpSettings repeated_settings; repeated_settings.method=LpMethod::kDualSimplex;
    repeated_settings.presolve=LpToggle::kOff; repeated_settings.threads=LpThreads::kSerial;
    repeated_settings.primal_feasibility_tolerance=1e-7;
    repeated_settings.dual_feasibility_tolerance=1e-7;
    kernel.configure(repeated_settings);
    compare(kernel,reference,"identical settings retain packed state");
    check(kernel.pinNodeStats().seeds==seeds_before_reconfigure,"repeated configure avoids tableau rebuild");
    const auto verified_before=kernel.pinNodeStats().full_verifications;
    const auto reused_before=kernel.pinNodeStats().certificate_reuses;
    int unchanged_col=0; double unchanged_lo=0, unchanged_up=9;
    kernel.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    reference.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    compare(kernel,reference,"satisfied bound reuses matrix certificate");
    check(kernel.pinNodeStats().certificate_reuses>reused_before,"zero certificate counter fired");
    check(kernel.pinNodeStats().full_verifications==verified_before,"no original CSC product for unchanged point");
    const double canonical_x=kernel.colValues()[0];
    kernel.mutableColValues()[0]=1234;
    kernel.mutableColDuals()[0]=-1234;
    compare(kernel,reference,"mutable overlays reset from canonical certificate");
    check(std::abs(kernel.colValues()[0]-canonical_x)<1e-8,"reused certificate republishes primal point");
    LpBasis cached_parent; kernel.getBasis(cached_parent);
    const auto hits_before=kernel.pinNodeStats().cache_hits;
    unchanged_up=0;
    kernel.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    reference.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    compare(kernel,reference,"cached parent child pivot");
    unchanged_up=10;
    kernel.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    reference.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    kernel.setBasis(cached_parent);
    compare(kernel,reference,"cached numerical parent restoration");
    check(kernel.pinNodeStats().cache_hits>hits_before,"basis checkpoint hit counter fired");
    for (int round=0;round<8;++round) {
      const int col=round%2; double lo=0, up=round%3==0 ? 0 : 10;
      kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
      check(!kernel.primalValuesValid(),"edit invalidates result");
      compare(kernel,reference,"column pin or restoration");
      up=10; kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
      compare(kernel,reference,"restore column bound");
      int row=0; lo=3+0.1*round; up=lo;
      kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
      compare(kernel,reference,"row pin with nonzero rhs");
      up=kLpInf; lo=3;
      kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
      compare(kernel,reference,"restore row bound");
    }
    check(kernel.pinNodeStats().pivots>0,"independent pivots actually ran");
    // Snapshot restoration keeps the packed numerical state, not just a basis.
    LpBasis parent; kernel.getBasis(parent);
    check(kernel.saveIterate()==LpReturn::kOk,"save numerical state");
    int row=0; double lo=4, up=kLpInf;
    kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compare(kernel,reference,"snapshot child");
    lo=3; kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    check(kernel.restoreIterate()==LpReturn::kOk,"restore numerical state");
    compare(kernel,reference,"snapshot restored");
    const double optimum=kernel.objectiveValue();
    check(std::abs(kernel.highs().getInfo().objective_function_value-optimum)<1e-7,"raw access synchronizes");
    compare(kernel,reference,"after raw access");
    // Crossed bounds and infeasibility are native fallbacks, never claims
    // made from an almost-zero packed pivot.
    int col=0; lo=2; up=1;
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    compare(kernel,reference,"crossed bounds refusal");
    lo=0; up=10;
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    compare(kernel,reference,"recover after infeasibility");
    kernel.changeCoefficient(0,0,1.1); reference.changeCoefficient(0,0,1.1);
    compare(kernel,reference,"structural edit invalidates tableau");
    compare(kernel,reference,"reseed after structural edit");
    LpSolveRequest limited; limited.hints=kLpHintNodeResolve|kLpHintBilevelPairTree;
    limited.method=LpMethod::kDualSimplex; limited.work_limit=0;
    LpSolveResult limited_result;
    const auto accepted=kernel.pinNodeStats().accepted;
    kernel.solve(limited,limited_result);
    check(kernel.pinNodeStats().accepted==accepted,"finite work bypasses kernel");
    limited.work_limit=kLpInf; limited.iteration_limit=0;
    kernel.solve(limited,limited_result);
    check(kernel.pinNodeStats().accepted==accepted,"finite iteration bypasses kernel");
    // Invalid bootstrap factors must be refused rather than published.
    kernel.setHighsOptionValue("time_limit",0.0);
    LpSolveRequest sticky; sticky.hints=kLpHintNodeResolve|kLpHintBilevelPairTree;
    kernel.solve(sticky,limited_result);
    check(kernel.pinNodeStats().accepted==accepted,"sticky time limit bypasses kernel");
    kernel.setHighsOptionValue("time_limit",kHighsInf);
    compare(kernel,reference,"recover from sticky time limit");
    LpBasis seed_basis; kernel.getBasis(seed_basis);
    const int* seed_header=kernel.basicHeader();
    std::vector<int> header(seed_header,seed_header+kernel.numRows());
    PinNodeLp corrupt;
    std::vector<double> zero_inverse(size_t(kernel.numRows())*kernel.numRows(),0);
    check(!corrupt.initialize(model,seed_basis,header.data(),zero_inverse,
          kernel.colValues(),kernel.rowValues(),kernel.colDuals(),kernel.rowDuals(),1e-7,1e-7),
          "corrupt inverse bootstrap refused");
  }
}
LpModel denseModel(int rows) {
  std::mt19937 rng(41827);
  std::uniform_real_distribution<double> random(0.2,1.0);
  LpModel m; m.num_row=rows; m.num_col=2*rows;
  m.col_lower.assign(m.num_col,0); m.col_upper.assign(m.num_col,10);
  m.row_lower.assign(rows,10); m.row_upper.assign(rows,kLpInf);
  m.col_cost.resize(m.num_col); m.a_start.push_back(0);
  for (int j=0;j<m.num_col;++j) {
    m.col_cost[j]=random(rng);
    for (int i=0;i<rows;++i) {
      m.a_index.push_back(i); m.a_value.push_back(random(rng));
    }
    m.a_start.push_back(m.a_index.size());
  }
  return m;
}
void fixedRelease() {
  auto model=smallModel(); model.col_cost[3]=3;
  HighsLpBackend kernel,reference;
  setup(kernel,model,true); setup(reference,model,false);
  compare(kernel,reference,"fixed-cost bootstrap");
  compare(kernel,reference,"fixed-cost seed");
  int col=3; double lo=2, up=10;
  const auto reused=kernel.pinNodeStats().certificate_reuses;
  kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
  compare(kernel,reference,"release fixed variable at same lower endpoint");
  check(kernel.pinNodeStats().certificate_reuses>reused,"fixed release rechecks dual sign without CSC work");
  lo=0;
  kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
  compare(kernel,reference,"release fixed variable moves primal point");
}

void finiteIterations() {
  HighsLpBackend kernel,reference;
  setup(kernel,smallModel(),true); setup(reference,smallModel(),false);
  compare(kernel,reference,"iteration-control bootstrap");
  compare(kernel,reference,"iteration-control seed");
  LpSettings settings; settings.iteration_limit=10000;
  kernel.configure(settings);
  const auto accepted=kernel.pinNodeStats().accepted;
  auto result=solve(kernel);
  check(result.status==LpStatus::kOptimal && kernel.pinNodeStats().accepted>accepted,
        "finite sticky node cap still accepts independent solves");
  check(kernel.pinNodeStats().finite_iteration_attempts>0,"finite cap instrument fired");
  settings.iteration_limit=1; kernel.configure(settings);
  int cols[2]={0,1}; double lo[2]={0,0},up[2]={0,0};
  kernel.changeColBounds(2,cols,lo,up);
  LpSolveRequest request; request.method=LpMethod::kDualSimplex;
  request.hints=kLpHintNodeResolve|kLpHintBilevelPairTree;
  kernel.solve(request,result);
  check(result.simplex_iterations>=0 && result.simplex_iterations<=1,
        "independent plus native fallback pivots respect sticky cap");
}

void iterationOverride() {
  LpModel model; model.num_col=4; model.num_row=2;
  model.col_cost={1,2,1,2}; model.col_lower={0,0,0,0}; model.col_upper={10,10,10,10};
  model.row_lower={1,1}; model.row_upper={kLpInf,kLpInf};
  model.a_start={0,1,2,3,4}; model.a_index={0,0,1,1}; model.a_value={1,1,1,1};
  HighsLpBackend kernel,reference;
  setup(kernel,model,true); setup(reference,model,false);
  compare(kernel,reference,"override bootstrap"); compare(kernel,reference,"override seed");
  LpSettings sticky; sticky.iteration_limit=1; kernel.configure(sticky);
  int cols[2]={0,2}; double lower[2]={0,0},upper[2]={0,0};
  kernel.changeColBounds(2,cols,lower,upper);
  LpSolveRequest request; request.method=LpMethod::kDualSimplex;
  request.hints=kLpHintNodeResolve|kLpHintBilevelPairTree; request.iteration_limit=10;
  LpSolveResult result; kernel.solve(request,result);
  check(result.status==LpStatus::kOptimal && result.simplex_iterations==2,
        "finite request overrides smaller sticky cap for two independent repairs");
  check(kernel.pinNodeStats().accepted_pivots[2]>0,"override actually took more than sticky allowance");
}

void revisedAdapter() {
#ifdef HBS_PIN_NODE_TEST_REVISED
  check(PinNodeRevisedLp::available(),"configured revised LAPACK lane has controllable serial BLAS");
#endif
  if(!PinNodeRevisedLp::available()) return;
  LpModel model; model.num_col=1; model.num_row=1024;
  model.col_cost={1}; model.col_lower={0}; model.col_upper={10};
  model.row_lower.assign(model.num_row,1); model.row_upper.assign(model.num_row,kLpInf);
  model.a_start={0,model.num_row};
  for(int i=0;i<model.num_row;++i) { model.a_index.push_back(i); model.a_value.push_back(1); }
  HighsLpBackend kernel,reference;
  setup(kernel,model,true); setup(reference,model,false);
  compare(kernel,reference,"revised adapter bootstrap");
  compare(kernel,reference,"revised adapter seed");
  check(kernel.pinNodeStats().revised_accepted>0,"large model actually reaches revised lane");
  LpSettings cap; cap.iteration_limit=10000; kernel.configure(cap);
  LpBasis parent; kernel.getBasis(parent); kernel.saveIterate();
  int row=0;
  while(row<model.num_row && kernel.rowBasisStatus(row)!=LpBasisStatus::kBasic) ++row;
  check(row<model.num_row,"revised test locates basic logical to force a pivot");
  double lower=2,upper=kLpInf;
  kernel.changeRowBounds(1,&row,&lower,&upper); reference.changeRowBounds(1,&row,&lower,&upper);
  compare(kernel,reference,"revised bound repair under finite sticky cap");
  check(kernel.pinNodeStats().revised_pivots>0,"revised independent pivot instrument fired");
  lower=1;
  kernel.changeRowBounds(1,&row,&lower,&upper); reference.changeRowBounds(1,&row,&lower,&upper);
  kernel.restoreIterate(); kernel.setBasis(parent);
  compare(kernel,reference,"revised checkpoint restore");
  check(kernel.dualEdgeWeights()==nullptr,"revised pricing makes no steepest-edge claim");
  LpSparseVector exported;
  check(kernel.basisInverseRow(0,exported)==LpReturn::kOk,"revised adapter checked inverse export");
  check(kernel.tableauRow(0,exported)==LpReturn::kOk,"revised adapter checked row export");
  check(kernel.tableauColumn(0,exported)==LpReturn::kOk,"revised adapter checked column export");
}

void rawObjectiveEscape() {
  for (bool restore_saved:{false,true}) {
    HighsLpBackend kernel,reference;
    setup(kernel,smallModel(),true); setup(reference,smallModel(),false);
    compare(kernel,reference,"raw-objective bootstrap");
    compare(kernel,reference,"raw-objective seed");
    LpBasis parent; kernel.getBasis(parent);
    check(kernel.saveIterate()==LpReturn::kOk,"raw-objective save independent parent");
    const HighsLpBackend& readonly=kernel;
    check(std::abs(readonly.highs().getInfo().objective_function_value-
                   reference.objectiveValue())<1e-7,"const raw access synchronizes objective");
    check(kernel.restoreIterate()==LpReturn::kOk,"const raw access retains independent snapshot");
    compare(kernel,reference,"const raw snapshot remains valid");
    (void)readonly.highs();
    const auto const_hits=kernel.pinNodeStats().cache_hits;
    kernel.setBasis(parent);
    check(kernel.pinNodeStats().cache_hits>const_hits,"const raw access retains basis cache");
    const auto hits=kernel.pinNodeStats().cache_hits;
    check(kernel.highs().changeColCost(0,10)!=HighsStatus::kError,"raw objective mutation");
    const int col=0; const double cost=10;
    reference.changeColCosts(1,&col,&cost);
    if (restore_saved) kernel.restoreIterate();
    else kernel.setBasis(parent);
    compare(kernel,reference,"mutable raw objective cannot restore old-cost core");
    check(std::abs(kernel.objectiveValue()-13)<1e-7,"raw objective uses changed costs");
    check(kernel.pinNodeStats().cache_hits==hits,"mutable raw access discards basis cache");
  }
}

void routingHints() {
  HighsLpBackend kernel,reference;
  setup(kernel,smallModel(),true); setup(reference,smallModel(),false);
  LpSolveRequest request; request.method=LpMethod::kDualSimplex;
  request.presolve=LpToggle::kOff;
  auto run=[&]() {
    LpSolveResult actual,expected;
    check(kernel.solve(request,actual)!=LpReturn::kError &&
          reference.solve(request,expected)!=LpReturn::kError,"routing solve call");
    check(actual.status==LpStatus::kOptimal && expected.status==LpStatus::kOptimal &&
          std::abs(actual.objective-expected.objective)<1e-7,"routing native comparison");
  };
  for (uint32_t hint:{uint32_t(kLpHintNone),uint32_t(kLpHintNodeResolve)}) {
    request.hints=hint; run(); run();
    check(kernel.pinNodeStats().attempts==0 && kernel.pinNodeStats().seeds==0 &&
          kernel.pinNodeStats().accepted==0,"ordinary/native warm hints cannot prepare or repair independently");
  }
  // The pure-pair tree bit is sufficient on its own. The old native fast
  // lane can be disabled without changing the independent engine's scope.
  request.hints=kLpHintBilevelPairTree; run();
  check(kernel.pinNodeStats().accepted>0 && kernel.pinNodeStats().seeds>0,
        "actual pair-tree hint activates independent preparation and repair");
  const auto attempts=kernel.pinNodeStats().attempts,seeds=kernel.pinNodeStats().seeds;
  const auto accepted=kernel.pinNodeStats().accepted;
  request.hints=kLpHintNodeResolve; run();
  check(kernel.pinNodeStats().attempts==attempts && kernel.pinNodeStats().seeds==seeds &&
        kernel.pinNodeStats().accepted==accepted,"native-only request cannot reseed after an independent episode");
  request.hints=kLpHintNodeResolve|kLpHintBilevelPairTree; run();
  check(kernel.pinNodeStats().accepted>accepted,"both routing hints remain compatible");
}

void engineSelector() {
  for (const char* engine:{"auto","packed","revised","invalid"}) {
    EngineEnvironment environment(engine);
    HighsLpBackend kernel,reference;
    setup(kernel,smallModel(),true); setup(reference,smallModel(),false);
    compare(kernel,reference,"selected-engine bootstrap");
    compare(kernel,reference,"selected-engine seed");
    const bool usable=std::string(engine)!="invalid" &&
        (std::string(engine)!="revised" || PinNodeRevisedLp::available());
    check((kernel.pinNodeStats().accepted>0)==usable,"selector availability/refusal");
    if (usable)
      check((kernel.pinNodeStats().revised_accepted>0)==(std::string(engine)=="revised"),
            "selector chooses revised on a small model only when forced");
  }
  // A forced packed experiment must retain its allocation cap, even when
  // another independent engine is available for this model.
  EngineEnvironment environment("packed");
  LpModel large; large.num_col=1; large.num_row=1024;
  large.col_cost={1}; large.col_lower={0}; large.col_upper={10};
  large.row_lower.assign(1024,1); large.row_upper.assign(1024,kLpInf);
  large.a_start={0,1024};
  for (int i=0;i<1024;++i) { large.a_index.push_back(i); large.a_value.push_back(1); }
  HighsLpBackend kernel,reference;
  setup(kernel,large,true); setup(reference,large,false);
  compare(kernel,reference,"forced packed cap bootstrap");
  compare(kernel,reference,"forced packed cap refusal");
  check(kernel.pinNodeStats().accepted==0 && kernel.pinNodeStats().seed_size_refusals>0,
        "forced packed refuses large allocation before preparation");
}

void packedHarris() {
  // Both positive structural columns can repair row0. Column1 has the
  // largest raw pivot, but its much larger second-row entry makes column0
  // the stronger equilibrated pivot. The fixed column sets row0's scale.
  for (double cost:{1e-8,1e-6}) {
    LpModel model; model.num_col=3; model.num_row=2;
    model.col_cost={cost,0,0}; model.col_lower={0,0,0};
    model.col_upper={kLpInf,kLpInf,0};
    model.row_lower={0,-kLpInf}; model.row_upper={kLpInf,kLpInf};
    model.a_start={0,1,3,4}; model.a_index={0,0,1,0};
    model.a_value={1,2,1000,1000};
    LpBasis basis; basis.valid=true;
    basis.col_status.assign(3,LpBasisStatus::kLower);
    basis.row_status.assign(2,LpBasisStatus::kBasic);
    const LpIndex header[2]={3,4};
    PinNodeLp packed;
    check(packed.initialize(model,basis,header,{1,0,0,1},{0,0,0},{0,0},
          model.col_cost,{0,0},1e-7,1e-7),"Harris logical-basis seed");
    model.row_lower[0]=1;
    LpSolveRequest request; LpSolveResult result;
    check(packed.repair(model.col_lower.data(),model.col_upper.data(),
          model.row_lower.data(),model.row_upper.data(),request,result),
          "Harris repair passes original-unit certificate");
    check(packed.pivots()==1,"Harris control needs exactly one pivot");
    check(packed.header()[0]==(cost<1e-7 ? 0 : 1),
          "Harris accepts normalized pivot only inside original-unit dual tolerance");
    check(result.max_primal_infeasibility<=1e-7 && result.max_dual_infeasibility<=1e-7,
          "Harris acceptance retains original-unit feasibility");
  }
}

void revisedDevex() {
  if (!PinNodeRevisedLp::available()) return;
  for (double pivot:{0.5,2.0}) {
    LpModel model; model.num_col=1; model.num_row=2;
    model.col_cost={0}; model.col_lower={0}; model.col_upper={kLpInf};
    model.row_lower={0,-kLpInf}; model.row_upper={kLpInf,kLpInf};
    model.a_start={0,2}; model.a_index={0,1};
    model.a_value={pivot,pivot==0.5 ? 2.0 : 3.0};
    LpBasis basis; basis.valid=true;
    basis.col_status={LpBasisStatus::kLower};
    basis.row_status.assign(2,LpBasisStatus::kBasic);
    const LpIndex header[2]={1,2};
    PinNodeRevisedLp revised;
    check(revised.initialize(model,basis,header,{0},{0,0},{0},{0,0},1e-7,1e-7),
          "Devex logical-frame seed");
    const PinNodeRevisedLp parent=revised;
    model.row_lower[0]=1;
    LpSolveRequest request; LpSolveResult first,second;
    auto repair=[&](LpSolveResult& result) {
      return revised.repair(model.col_lower.data(),model.col_upper.data(),
          model.row_lower.data(),model.row_upper.data(),request,result);
    };
    check(repair(first),"Devex hand-computed pivot accepted");
    check(revised.pivots()==1 && revised.devexResets()==0,
          "first Devex pivot keeps identity frame");
    const std::vector<double> weights=revised.devexWeights();
    check(weights[0]==(pivot==0.5 ? 4 : 1) && weights[1]==(pivot==0.5 ? 16 : 9),
          "Devex pivotal/other weights and unit floor match hand calculation");
    check(revised.edgeWeights().empty(),"approximate Devex never exports exact DSE");
    std::vector<double> inverse(2),column(2);
    for (int i=0;i<2;++i)
      check(revised.inverseRow(i,inverse.data()),"Devex checked inverse export");
    check(revised.tableauColumn(0,column.data()),"Devex checked column export");
    revised=parent;
    check(repair(second),"restored Devex child accepted");
    check(first.simplex_iterations==second.simplex_iterations &&
          revised.devexWeights()==weights && revised.devexResets()==0,
          "checkpoint restores deterministic Devex pricing state");
  }
}

void revisedTilePricing() {
  if (!PinNodeRevisedLp::available()) return;
  for (bool dense:{false,true}) {
    LpModel model; model.num_row=129; model.num_col=257;
    model.col_cost.assign(257,0); model.col_lower.assign(257,0);
    model.col_upper.assign(257,kLpInf);
    model.row_lower.assign(129,-kLpInf); model.row_upper.assign(129,kLpInf);
    model.a_start.push_back(0);
    for (int j=0;j<257;++j) {
      for (int i=0;i<129;++i) {
        if (!dense && !(i<128 && j<128) && !(i==128 && j==256) && !(i==0 && j==128)) continue;
        double a=0.125+0.0625*((i+7*j)%13);
        if (i==128 && j==256) a=1e-180;
        if (i==0 && j==128) a=-0.0;
        model.a_index.push_back(i); model.a_value.push_back(a);
      }
      model.a_start.push_back(int(model.a_value.size()));
    }
    LpBasis basis; basis.valid=true;
    basis.col_status.assign(257,LpBasisStatus::kLower);
    basis.row_status.assign(129,LpBasisStatus::kBasic);
    std::vector<LpIndex> header(129);
    for (int i=0;i<129;++i) header[i]=257+i;
    PinNodeRevisedLp revised;
    check(revised.initialize(model,basis,header.data(),std::vector<double>(257,0),
          std::vector<double>(129,0),std::vector<double>(257,0),
          std::vector<double>(129,0),1e-7,1e-7),"partial-tile logical seed");
    std::vector<std::vector<double>> inverses(5,std::vector<double>(129,0));
    for (int i=0;i<129;++i) inverses[0][i]=(i%2 ? -1.0 : 1.0)*(1+0.1*(i%3));
    inverses[1][128]=1;
    inverses[2][0]=1e-150;
    inverses[3][64]=-0.0;
    inverses[4][0]=1; inverses[4][128]=1e-150;
    for (const auto& inverse:inverses) {
      const auto nnz=revised.pricedRowNonzeros(),positions=revised.pricedRowPositions();
      const auto entries=revised.pricedTileEntries(),full=revised.pricedFullEntries();
      std::vector<double> product;
      check(revised.priceForTesting(inverse,product),"tiled pricing finite product");
      for (int j=0;j<257;++j) {
        double expected=0,magnitude=0;
        for (int k=model.a_start[j];k<model.a_start[j+1];++k) {
          const double term=inverse[model.a_index[k]]*model.a_value[k];
          expected+=term; magnitude+=std::abs(term);
        }
        check(std::abs(product[j]-expected)<=1e-12*magnitude+1e-300,
              "tiled product equals original CSC including tiny nonzeros");
      }
      for (int i=0;i<129;++i)
        check(product[257+i]==inverse[i] && (inverse[i]!=0 ||
              std::signbit(product[257+i])==std::signbit(inverse[i])),
              "pricing logical copy preserves inverse and signed zero");
      const auto nonzeros=std::count_if(inverse.begin(),inverse.end(),[](double x) { return x!=0; });
      check(revised.pricedRowNonzeros()-nnz==nonzeros &&
            revised.pricedRowPositions()-positions==129 &&
            revised.pricedFullEntries()-full==129*257,"exact pricing traffic counters");
      const auto visited=revised.pricedTileEntries()-entries;
      check(visited>=0 && visited<=129*257,"partial tiles stay within full product volume");
      const bool first_active=std::any_of(inverse.begin(),inverse.begin()+128,[](double x) { return x!=0; });
      const bool last_active=inverse[128]!=0;
      const LpCount expected_slots=dense ?
          (first_active ? 128*257 : 0)+(last_active ? 257 : 0) :
          (first_active ? 128*128 : 0)+(last_active ? 1 : 0);
      check(visited==expected_slots,"panel traffic counts exact full and partial tile dimensions");
      if (!nonzeros) check(visited==0,"zero row tiles perform no structural product");
      if (!dense) check(visited<129*257,"empty panels are excluded from block matrix pricing");
    }
    check(revised.pricedRowNonzeros()>0 && revised.pricedTileEntries()>0,
          "pricing traffic diagnostic actually fires");
  }
}

void denseSequence(int rows,int repetitions,bool benchmark) {
  const auto model=denseModel(rows);
  HighsProfiling candidate_profile,reference_profile;
  HighsLpBackend candidate,reference;
  highs::parallel::initialize_scheduler();
  candidate.setEntry(HighsLpEntry::kOptimizeLp);
  reference.setEntry(HighsLpEntry::kOptimizeLp);
  candidate.initializeSingleThreadedProfiling(&candidate_profile);
  reference.initializeSingleThreadedProfiling(&reference_profile);
  HighsOptions options;
  HighsLpRelaxation::applyRelaxationTuning(candidate,options);
  HighsLpRelaxation::applyRelaxationTuning(reference,options);
  setup(candidate,model,true); setup(reference,model,false);
  compare(candidate,reference,"dense bootstrap");
  compare(candidate,reference,"dense seed");
  double seconds[2]={0,0};
  for (int mode=0;mode<2;++mode) {
    auto& b=mode==0 ? reference : candidate;
    const auto start=std::chrono::steady_clock::now();
    for (int k=0;k<repetitions;++k) {
      int row=k%rows; double lo=10+0.03*(k%7), up=kLpInf;
      check(b.changeRowBounds(1,&row,&lo,&up)!=LpReturn::kError,"dense row edit");
      auto result=solve(b);
      check(result.status==LpStatus::kOptimal,"dense optimal");
    }
    seconds[mode]=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  }
  check(std::abs(candidate.objectiveValue()-reference.objectiveValue())<1e-6,"dense sequence final objective");
  check(candidate.pinNodeStats().accepted>0,"dense independent lane accepted");
  if (!benchmark) compare(candidate,reference,"dense sequence checked factor and norm exports");
  if (benchmark) {
    const auto& s=candidate.pinNodeStats();
    std::cout<<"rows="<<rows<<" cols="<<2*rows<<" repetitions="<<repetitions
      <<" native_seconds="<<seconds[0]<<" pin_seconds="<<seconds[1]
      <<" accepted="<<s.accepted<<" declined="<<s.declined
      <<" pivots="<<s.pivots<<" prepare="<<s.prepare_seconds
      <<" verify="<<s.verify_seconds<<" density="<<s.density<<"\n";
  }
}
}
int main(int argc,char** argv) {
  if (argc>1 && std::string(argv[1])=="--benchmark") {
    denseSequence(argc>2 ? std::stoi(argv[2]) : 80,argc>3 ? std::stoi(argv[3]) : 1000,true);
  } else {
    EngineEnvironment environment("auto");
    scenarios(); fixedRelease(); finiteIterations(); iterationOverride(); revisedAdapter();
    rawObjectiveEscape(); routingHints(); engineSelector(); packedHarris(); revisedDevex(); revisedTilePricing();
    denseSequence(12,80,false); denseSequence(13,80,false);
    std::cout<<"Pin-node LP tests passed\n";
  }
}
