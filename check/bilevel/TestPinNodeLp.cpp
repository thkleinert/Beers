#include "lp_iface/pin/PinTimers.h"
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

void testPinNodeCsrPricing();
void testPinNodeAnchorProducts();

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
// ---- engine `sparse` (pinlp, M3) -----------------------------------------
// Outcomes that prune the same node: Cutoff, Infeasible, Optimal above cutoff.
bool pruned(const LpSolveResult& r,double cutoff) {
  return r.status==LpStatus::kObjectiveCutoff || r.status==LpStatus::kInfeasible ||
      (r.status==LpStatus::kOptimal && r.objective>cutoff);
}
LpSolveResult solveWith(HighsLpBackend& b,double cutoff,LpCount iterations=kLpCountInf) {
  LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff;
  r.hints=kLpHintNodeResolve|kLpHintBilevelPairTree;
  r.objective_cutoff=cutoff; r.iteration_limit=iterations;
  LpSolveResult result;
  check(b.solve(r,result)!=LpReturn::kError,"solve call");
  return result;
}
// The tree's Farkas consumer (HighsLpRelaxation::storeDualInfProof): w > 0
// pairs with row upper, w < 0 with row lower; the proof w^T A x <= rhs must
// be violated by every x in the column box.
void checkFarkas(HighsLpBackend& b,const char* label,bool strict=true) {
  bool has_ray=false; LpSparseVector w;
  check(b.getFarkasRay(has_ray,w)==LpReturn::kOk && has_ray,std::string(label)+": ray exported");
  check(b.lastResult().basis_valid,std::string(label)+": basis valid with ray");
  LpModel model; b.getModel(model);
  double rhs=0; std::vector<double> ap(model.num_col,0.0);
  for (int k=0;k<w.count;++k) {
    const int i=w.index[k]; const double wi=w.array[i];
    if (!strict && (std::abs(wi)<=1e-9 || (wi>0 ? model.row_upper[i]>=kLpInf : model.row_lower[i]<=-kLpInf))) {
      w.array[i]=0; continue;  // what the tree's consumer skips
    }
    if (wi>0) { check(model.row_upper[i]<kLpInf,std::string(label)+": finite upper"); rhs+=wi*model.row_upper[i]; }
    else if (wi<0) { check(model.row_lower[i]>-kLpInf,std::string(label)+": finite lower"); rhs+=wi*model.row_lower[i]; }
  }
  for (int j=0;j<model.num_col;++j)
    for (int e=model.a_start[j];e<model.a_start[j+1];++e) ap[j]+=w.array[model.a_index[e]]*model.a_value[e];
  double minimum=0;
  for (int j=0;j<model.num_col;++j) {
    if (ap[j]>0) { check(model.col_lower[j]>-kLpInf,std::string(label)+": bounded proof"); minimum+=ap[j]*model.col_lower[j]; }
    else if (ap[j]<0) { check(model.col_upper[j]<kLpInf,std::string(label)+": bounded proof"); minimum+=ap[j]*model.col_upper[j]; }
  }
  check(minimum>rhs+1e-9,std::string(label)+": proof min_x w^T A x > rhs");
}
void compareSparse(HighsLpBackend& kernel,HighsLpBackend& reference,const char* label,
                   double cutoff=kLpInf) {
  auto a=solveWith(kernel,cutoff), b=solveWith(reference,cutoff);
  const std::string l(label);
  if (pruned(a,cutoff) || pruned(b,cutoff)) {
    check(pruned(a,cutoff) && pruned(b,cutoff),l+": prune-equivalent status");
    if (a.status==LpStatus::kInfeasible && kernel.pinNodeStats().sparse_status[3]>0) checkFarkas(kernel,(l+" [kernel]").c_str());
    if (b.status==LpStatus::kInfeasible) checkFarkas(reference,(l+" [native]").c_str(),false);
    if (a.status==LpStatus::kObjectiveCutoff) {
      check(kernel.dualValuesValid() && kernel.rowDuals().size()==size_t(kernel.numRows()),l+": cutoff duals");
      if (kernel.pinNodeStats().sparse_status[2]>0)
        check(a.objective>cutoff,l+": cutoff objective is the verified bound above the cutoff");
    }
    return;
  }
  check(a.status==b.status,l+": status");
  if (a.status!=LpStatus::kOptimal) return;
  check(std::abs(a.objective-b.objective)<1e-7*(1+std::abs(b.objective)),l+": objective");
  check(std::abs(kernel.objectiveValue()-a.objective)<1e-9*(1+std::abs(a.objective)),l+": objectiveValue");
  check(a.max_primal_infeasibility<=1e-7 && a.max_dual_infeasibility<=1e-7,l+": residuals");
  check(kernel.primalValuesValid() && kernel.dualValuesValid(),l+": valid solution");
  // Independent KKT check of the exported point in original units.
  LpModel m; kernel.getModel(m);
  const auto& x=kernel.colValues(); const auto& rv=kernel.rowValues();
  const auto& y=kernel.rowDuals(); const auto& d=kernel.colDuals();
  double obj=m.offset;
  for (int j=0;j<m.num_col;++j) {
    obj+=m.col_cost[j]*x[j];
    check(x[j]>=m.col_lower[j]-1e-7 && x[j]<=m.col_upper[j]+1e-7,l+": column bound");
    double dj=m.col_cost[j], act=0;
    for (int e=m.a_start[j];e<m.a_start[j+1];++e) dj-=y[m.a_index[e]]*m.a_value[e];
    (void)act;
    check(std::abs(dj-d[j])<1e-7*(1+std::abs(dj)),l+": reduced cost = c - A^T y");
  }
  std::vector<double> activity(m.num_row,0.0);
  for (int j=0;j<m.num_col;++j)
    for (int e=m.a_start[j];e<m.a_start[j+1];++e) activity[m.a_index[e]]+=m.a_value[e]*x[j];
  for (int i=0;i<m.num_row;++i) {
    check(std::abs(activity[i]-rv[i])<1e-7*(1+std::abs(rv[i])),l+": row value = activity");
    check(rv[i]>=m.row_lower[i]-1e-7 && rv[i]<=m.row_upper[i]+1e-7,l+": row bound");
  }
  check(std::abs(obj-a.objective)<1e-7*(1+std::abs(obj)),l+": objective of exported point");
  LpBasis basis; kernel.getBasis(basis); check(basis.valid && basis.exact,l+": valid basis");
}
// Basis-matrix exports of the sparse engine equal native's on the same basis.
void compareExports(HighsLpBackend& kernel,HighsLpBackend& reference,const char* label) {
  LpBasis basis; kernel.getBasis(basis);
  LpBasis plain=basis; plain.payload_backend=LpBackendKind::kNone;
  plain.payload_tags[0]=plain.payload_tags[1]=-1;
  check(reference.setBasis(plain)==LpReturn::kOk,"reference basis");
  LpSolveRequest r; r.method=LpMethod::kDualSimplex; LpSolveResult result;
  reference.solve(r,result);
  check(result.status==LpStatus::kOptimal,"reference re-solve");
  const int m=kernel.numRows(), n=kernel.numCols();
  const int* hk=kernel.basicHeader(); const int* hr=reference.basicHeader();
  check(hk && hr,std::string(label)+": headers");
  std::vector<int> header_k(hk,hk+m), header_r(hr,hr+m);
  std::vector<double> a(m),b(m),ta(n),tb(n);
  for (int p=0;p<m;++p) {
    int q=-1; for (int k=0;k<m;++k) if (header_r[k]==header_k[p]) q=k;
    check(q>=0,std::string(label)+": same basic set");
    check(kernel.basisInverseRowDense(p,a.data())==LpReturn::kOk &&
          reference.basisInverseRowDense(q,b.data())==LpReturn::kOk,"inverse rows");
    for (int i=0;i<m;++i) check(std::abs(a[i]-b[i])<1e-9*(1+std::abs(b[i])),std::string(label)+": inverse row");
    check(kernel.tableauRowDense(p,ta.data())==LpReturn::kOk &&
          reference.tableauRowDense(q,tb.data())==LpReturn::kOk,"tableau rows");
    for (int j=0;j<n;++j) check(std::abs(ta[j]-tb[j])<1e-9*(1+std::abs(tb[j])),std::string(label)+": tableau row");
  }
  LpSparseVector ca,cb;
  for (int j=0;j<n;++j) {
    check(kernel.tableauColumn(j,ca)==LpReturn::kOk && reference.tableauColumn(j,cb)==LpReturn::kOk,"columns");
    for (int p=0;p<m;++p) {
      int q=-1; for (int k=0;k<m;++k) if (header_r[k]==header_k[p]) q=k;
      check(std::abs(ca.array[p]-cb.array[q])<1e-9*(1+std::abs(cb.array[q])),std::string(label)+": tableau column");
    }
  }
}
void sparseScenarios() {
  EngineEnvironment environment("sparse");
  auto model=smallModel();
  HighsLpBackend kernel,reference;
  setup(kernel,model,true); setup(reference,model,false);
  compareSparse(kernel,reference,"sparse bootstrap");
  check(kernel.pinNodeStats().sparse_seeds==1,"seed after the native optimum");
  compareSparse(kernel,reference,"sparse zero pivot");
  check(kernel.pinNodeStats().accepted>0 && kernel.pinNodeStats().sparse_zero_pivot>0,"sparse accepted zero pivot");
  compareExports(kernel,reference,"exports at seed");
  // Pins, releases and row pins with a nonzero rhs.
  for (int round=0;round<8;++round) {
    const int col=round%2; double lo=0, up=round%3==0 ? 0 : 10;
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    check(!kernel.primalValuesValid(),"edit invalidates result");
    compareSparse(kernel,reference,"sparse column pin");
    up=10; kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    compareSparse(kernel,reference,"sparse column release");
    int row=0; lo=3+0.1*round; up=lo;
    kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compareSparse(kernel,reference,"sparse row pin");
    up=kLpInf; lo=3;
    kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compareSparse(kernel,reference,"sparse row release");
  }
  check(kernel.pinNodeStats().sparse_iterations>0,"sparse pivots ran");
  check(kernel.pinNodeStats().sparse_full_diffs==0,"warm path used the edit log only");
  compareExports(kernel,reference,"exports after pivots");
  // Infeasible node (x, y <= 1 against x + y >= 3): returned, not declined,
  // with a ray the tree's proof builder accepts.
  {
    const int cols[2]={0,1}; const double lo[2]={0,0}, up[2]={1,1};
    const auto declined=kernel.pinNodeStats().declined;
    kernel.changeColBounds(2,cols,lo,up); reference.changeColBounds(2,cols,lo,up);
    compareSparse(kernel,reference,"sparse infeasible node");
    check(kernel.lastResult().status==LpStatus::kInfeasible,"sparse infeasible status");
    check(kernel.pinNodeStats().declined==declined && kernel.pinNodeStats().sparse_status[3]>0,
          "infeasible node answered by the engine");
    const double up2[2]={10,10};
    kernel.changeColBounds(2,cols,lo,up2); reference.changeColBounds(2,cols,lo,up2);
    compareSparse(kernel,reference,"sparse recover after infeasible");
  }
  // Cutoff: a child whose bound passes the cutoff.
  {
    compareSparse(kernel,reference,"sparse parent");
    const double parent=kernel.objectiveValue();
    LpBasis parent_basis; kernel.getBasis(parent_basis);
    int row=0; double lo=6, up=kLpInf;
    kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compareSparse(kernel,reference,"sparse cutoff child",parent+0.5);
    lo=3; kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    const auto tags=kernel.pinNodeStats().sparse_hit_tag;
    kernel.setBasis(parent_basis);
    check(kernel.pinNodeStats().sparse_hit_tag==tags+1,"tagged checkpoint hit");
    compareSparse(kernel,reference,"sparse restored parent");
    check(std::abs(kernel.objectiveValue()-parent)<1e-9*(1+std::abs(parent)),"restored parent objective");
    // M4e: the restore replays the edits since the parent's epoch from the
    // edit history instead of a full diff.
    // (a parent whose state is a shared base after zero-pivot solves has no
    // epoch: full diff).
    check(kernel.pinNodeStats().sparse_full_diffs+kernel.pinNodeStats().sparse_log_replays>0,
          "restore path diffs the bounds (full or edit history)");
    // The same statuses without the tag: hash path.
    LpBasis untagged=parent_basis; untagged.payload_backend=LpBackendKind::kNone;
    untagged.payload_tags[0]=untagged.payload_tags[1]=-1;
    lo=4; kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compareSparse(kernel,reference,"sparse child before hash restore");
    lo=3; kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    const auto hashes=kernel.pinNodeStats().sparse_hit_hash+kernel.pinNodeStats().sparse_hit_same;
    kernel.setBasis(untagged);
    check(kernel.pinNodeStats().sparse_hit_hash+kernel.pinNodeStats().sparse_hit_same>hashes,"status hash hit");
    compareSparse(kernel,reference,"sparse hash restored parent");
  }
  // Foreign basis: the slack basis -> cold start in the engine.
  {
    LpBasis slack; slack.valid=true; slack.exact=false;
    slack.col_status.assign(model.num_col,LpBasisStatus::kLower);
    slack.row_status.assign(model.num_row,LpBasisStatus::kBasic);
    slack.col_status[2]=LpBasisStatus::kZero;
    const auto cold=kernel.pinNodeStats().sparse_cold;
    kernel.setBasis(slack);
    compareSparse(kernel,reference,"sparse cold restore");
    check(kernel.pinNodeStats().sparse_cold==cold+1 && kernel.pinNodeStats().sparse_cold_restores>0,"cold restore in engine");
  }
  // Iterate snapshot.
  {
    check(kernel.saveIterate()==LpReturn::kOk,"save");
    const double before=kernel.objectiveValue();
    int row=0; double lo=4, up=kLpInf;
    kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compareSparse(kernel,reference,"sparse snapshot child");
    lo=3; kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    check(kernel.restoreIterate()==LpReturn::kOk,"restore");
    compareSparse(kernel,reference,"sparse snapshot restored");
    check(std::abs(kernel.objectiveValue()-before)<1e-9*(1+std::abs(before)),"snapshot objective");
  }
  // Mutable exports detach (C8): the next solve republishes the engine point.
  {
    const double x0=kernel.colValues()[0];
    kernel.mutableColValues()[0]=1234; kernel.mutableColDuals()[0]=-1234;
    check(kernel.colValues()[0]==1234,"overlay visible until the next solve");
    compareSparse(kernel,reference,"sparse after overlay");
    check(std::abs(kernel.colValues()[0]-x0)<1e-8,"engine point republished");
  }
  // Iteration limit is returned (with a valid basis), not declined.
  {
    const int cols[2]={0,1}; const double lo[2]={0,0}, up[2]={0,0};
    kernel.changeColBounds(2,cols,lo,up); reference.changeColBounds(2,cols,lo,up);
    const auto declined=kernel.pinNodeStats().declined;
    auto a=solveWith(kernel,kLpInf,1);
    check(a.status==LpStatus::kIterationLimit || a.status==LpStatus::kOptimal ||
          a.status==LpStatus::kInfeasible,"iteration-limited outcome");
    check(a.simplex_iterations<=1 && kernel.pinNodeStats().declined==declined,"iteration limit not declined");
    const double up2[2]={10,10};
    kernel.changeColBounds(2,cols,lo,up2); reference.changeColBounds(2,cols,lo,up2);
    compareSparse(kernel,reference,"sparse after iteration limit");
  }
  // Raw access synchronizes; structural edits reload the workspace.
  {
    const HighsLpBackend& readonly=kernel;
    check(std::abs(readonly.highs().getInfo().objective_function_value-kernel.objectiveValue())<1e-7,
          "raw access synchronizes");
    compareSparse(kernel,reference,"sparse after raw access");
    const auto loads=kernel.pinNodeStats().sparse_loads;
    kernel.changeCoefficient(0,0,1.1); reference.changeCoefficient(0,0,1.1);
    compareSparse(kernel,reference,"sparse structural edit");
    compareSparse(kernel,reference,"sparse after structural edit");
    check(kernel.pinNodeStats().sparse_loads==loads+1,"workspace reloaded after structural edit");
  }
  // Maximize: refused by the engine, every solve is native.
  {
    HighsLpBackend kmax,rmax;
    setup(kmax,smallModel(LpSense::kMaximize),true); setup(rmax,smallModel(LpSense::kMaximize),false);
    compareSparse(kmax,rmax,"maximize bootstrap"); compareSparse(kmax,rmax,"maximize second");
    check(kmax.pinNodeStats().accepted==0 && kmax.pinNodeStats().seed_size_refusals>0,"maximize refused");
  }
}

// Random bounded LPs with many pin/release/restore steps: every engine
// answer (Optimal, Cutoff, Infeasible) is checked against native.
void sparseRandomSequences() {
  EngineEnvironment environment("sparse");
  std::mt19937 rng(20261019);
  for (int instance=0;instance<12;++instance) {
    const int rows=4+instance%7, cols=2*rows+instance%5;
    std::uniform_real_distribution<double> coef(-1,1), cost(0.1,2);
    LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
    m.col_lower.assign(cols,0); m.col_upper.assign(cols,5);
    m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
    m.col_cost.resize(cols); m.a_start.push_back(0);
    for (int j=0;j<cols;++j) {
      m.col_cost[j]=cost(rng);
      for (int i=0;i<rows;++i) if ((rng()%3)!=0 || i==j%rows) {
        double v=coef(rng); if (std::abs(v)<0.1) v=0.5;
        m.a_index.push_back(i); m.a_value.push_back(i==j%rows ? std::abs(v)+0.5 : v);
      }
      m.a_start.push_back(m.a_index.size());
    }
    HighsLpBackend kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    compareSparse(kernel,reference,"random bootstrap");
    std::vector<LpBasis> stack;
    for (int step=0;step<60;++step) {
      const int what=rng()%5;
      if (what<=1) {
        const int j=rng()%cols; const double lo=0, up=(rng()%2) ? 0 : 5;
        kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
      } else if (what==2) {
        const int i=rng()%rows; const double lo=1+(rng()%3), up=(rng()%2) ? lo : kLpInf;
        kernel.changeRowBounds(1,&i,&lo,&up); reference.changeRowBounds(1,&i,&lo,&up);
      } else if (what==3 && !stack.empty()) {
        kernel.setBasis(stack[rng()%stack.size()]);
      } else {
        LpBasis b; kernel.getBasis(b); stack.push_back(b);
      }
      const double cutoff=(rng()%4==0) ? 3.0+(rng()%5) : kLpInf;
      compareSparse(kernel,reference,"random step",cutoff);
    }
    check(kernel.pinNodeStats().accepted>0,"random sequence accepted solves");
  }
}

// Shared checkpoints (M4): states reached by zero-pivot solves share their
// base checkpoint instead of copying it; restoring such a state (its tag)
// diffs the requested bounds against the base.  Chains of small bound
// edits with a getBasis after every solve and restores of random earlier
// tags, every answer checked against native.  (A restored tag is a warm
// start, so a wrong share costs pivots, not answers: this guards the
// bound handling of shared restores.)
void sparseSharedSnapshots() {
  EngineEnvironment environment("sparse");
  std::mt19937 rng(20261020);
  int64_t shared=0;
  for (int instance=0;instance<10;++instance) {
    const int rows=5+instance%6, cols=3*rows;
    std::uniform_real_distribution<double> coef(0.1,1), cost(0.1,2);
    LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
    m.col_lower.assign(cols,0); m.col_upper.assign(cols,4);
    m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
    m.col_cost.resize(cols); m.a_start.push_back(0);
    for (int j=0;j<cols;++j) {
      m.col_cost[j]=cost(rng);
      for (int i=0;i<rows;++i) if ((rng()%2)!=0 || i==j%rows) {
        m.a_index.push_back(i); m.a_value.push_back(coef(rng));
      }
      m.a_start.push_back(m.a_index.size());
    }
    HighsLpBackend kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    compareSparse(kernel,reference,"shared bootstrap");
    std::vector<LpBasis> stack;
    for (int step=0;step<80;++step) {
      LpBasis b; kernel.getBasis(b); stack.push_back(b);
      const int what=rng()%6;
      // Upper bounds of nonbasic-at-lower columns: mostly zero-pivot edits.
      const int j=rng()%cols; const double lo=0, up=1+(rng()%4);
      kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
      if (what==0) {
        const int k=rng()%cols; const double z=0;
        kernel.changeColBounds(1,&k,&z,&z); reference.changeColBounds(1,&k,&z,&z);
      } else if (what==1) {
        kernel.setBasis(stack[rng()%stack.size()]);
      }
      compareSparse(kernel,reference,"shared step",(rng()%5==0) ? 2.0+(rng()%4) : kLpInf);
    }
    shared+=kernel.sparseSharedSnapshots();
  }
  check(shared>0,"zero-pivot states shared their base checkpoint");
}

// Deterministic work clock (M4f): engine solves charge the engine's own
// iteration solve work (BasisFactor::iterationWork, in native tick units),
// so effort() grows with every pivoting engine solve and stays comparable
// to native's ticks on the same sequence (the M4 per-iteration native rate
// charged neos-1337307 ~35x less).  The band is loose on purpose: a small
// LP does not calibrate anything, it only catches a clock that stands still
// or is off by orders of magnitude.  Also checks the M4 rate mode knob.
void sparseWorkCharge() {
  EngineEnvironment environment("sparse");
  std::mt19937 rng(20261019);
  const int rows=40, cols=120;
  std::uniform_real_distribution<double> coef(0.1,1), cost(0.1,2);
  LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
  m.col_lower.assign(cols,0); m.col_upper.assign(cols,4);
  m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
  m.col_cost.resize(cols); m.a_start.push_back(0);
  for (int j=0;j<cols;++j) {
    m.col_cost[j]=cost(rng);
    for (int i=0;i<rows;++i) if ((rng()%4)==0 || i==j%rows) {
      m.a_index.push_back(i); m.a_value.push_back(coef(rng));
    }
    m.a_start.push_back(m.a_index.size());
  }
  HighsLpBackend kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  compareSparse(kernel,reference,"work bootstrap");
  const double kernel0=kernel.effort(), reference0=reference.effort();
  int64_t pivoting=0, grew=0;
  for (int step=0;step<120;++step) {
    const int j=rng()%cols; const double lo=0, up=(rng()%3)==0 ? 0.0 : 1.0+(rng()%3);
    kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
    const int64_t pivots0=kernel.pinNodeStats().sparse_iterations;
    const double before=kernel.effort();
    compareSparse(kernel,reference,"work step");
    check(kernel.effort()>=before,"engine work clock is monotone");
    if (kernel.pinNodeStats().sparse_iterations>pivots0) {
      ++pivoting;
      grew+=kernel.effort()>before;
    }
  }
  check(pivoting>10,"work sequence pivots in the engine");
  check(grew==pivoting,"every pivoting engine solve charges work");
  const double charged=kernel.effort()-kernel0, native=reference.effort()-reference0;
  check(native>0 && charged>0.05*native && charged<20*native,
        "engine work charge within 20x of native ticks on the same sequence");
  // Last: the raw accessor synchronizes the native solver.
  const double nativeTicks=static_cast<const HighsLpBackend&>(kernel).highs().cumulativeSyntheticTick();
  check(std::fabs(kernel.pinNodeStats().sparse_ticks-(kernel.effort()-nativeTicks))<=
            1e-6*std::max(1.0,kernel.pinNodeStats().sparse_ticks),
        "sparse_ticks reports the charged engine work");
}

// Checkpoint cache policy (M4d): the root checkpoint (first of its
// generation) and a checkpoint requested twice survive hundreds of younger
// records nobody requests (the lambda-probe pattern that evicted the root
// on OR5x500); under plain LRU (HBS_PIN_CACHE_POLICY=lru) both are cold
// restores.  Every answer is checked against native.
void sparseCacheTiers(bool lru) {
  EngineEnvironment environment("sparse");
#ifndef _WIN32
  if (lru) setenv("HBS_PIN_CACHE_POLICY","lru",1); else unsetenv("HBS_PIN_CACHE_POLICY");
#else
  if (lru) return;
#endif
  std::mt19937 rng(20261021);
  const int rows=6, cols=18;
  std::uniform_real_distribution<double> coef(0.1,1), cost(0.1,2);
  LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
  m.col_lower.assign(cols,0); m.col_upper.assign(cols,4);
  m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
  m.col_cost.resize(cols); m.a_start.push_back(0);
  for (int j=0;j<cols;++j) {
    m.col_cost[j]=cost(rng);
    for (int i=0;i<rows;++i) if ((rng()%2)!=0 || i==j%rows) {
      m.a_index.push_back(i); m.a_value.push_back(coef(rng));
    }
    m.a_start.push_back(m.a_index.size());
  }
  HighsLpBackend kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  compareSparse(kernel,reference,"tiers bootstrap");
  LpBasis root, hot; kernel.getBasis(root);
  for (int step=0;step<300;++step) {
    const int j=rng()%cols; const double lo=0, up=1+(rng()%4);
    kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
    if (step==5) kernel.getBasis(hot);
    if (step==20 || step==40) kernel.setBasis(hot);
    compareSparse(kernel,reference,"tiers step");
    LpBasis b; kernel.getBasis(b);  // a record nobody requests
  }
  const auto& s=kernel.pinNodeStats();
  const auto tag=s.sparse_hit_tag, cold=s.sparse_cold_restores;
  check(tag>=2,"hot checkpoint hit while recent");
  kernel.setBasis(hot);
  compareSparse(kernel,reference,"tiers hot restore");
  kernel.setBasis(root);
  compareSparse(kernel,reference,"tiers root restore");
  // Under LRU the tags miss (a status-hash hit or a cold restore serves them).
  if (lru) check(s.sparse_hit_tag==tag && s.sparse_cold_restores+s.sparse_hit_hash+s.sparse_hit_same>cold,
                 "plain LRU evicts root and hot checkpoints");
  else check(s.sparse_hit_tag==tag+2 && s.sparse_cold_restores==cold,"root and hot checkpoints protected");
#ifndef _WIN32
  unsetenv("HBS_PIN_CACHE_POLICY");
#endif
}

// Path class (M4d, opt-in HBS_PIN_CACHE_PATH=1): a checkpoint P whose
// subtree is explored DFS (60 dives of 4 records under its child Q, about
// 240 younger records) is an ancestor of the live state throughout and
// survives; with HBS_PIN_CACHE_PATH=0 (default) it is evicted.  Every
// answer is checked against native.
void sparseCachePath(bool path) {
  EngineEnvironment environment("sparse");
#ifndef _WIN32
  setenv("HBS_PIN_CACHE_PATH",path ? "1" : "0",1);
#else
  if (!path) return;
#endif
  std::mt19937 rng(20261022);
  const int rows=6, cols=18;
  std::uniform_real_distribution<double> coef(0.1,1), cost(0.1,2);
  LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
  m.col_lower.assign(cols,0); m.col_upper.assign(cols,4);
  m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
  m.col_cost.resize(cols); m.a_start.push_back(0);
  for (int j=0;j<cols;++j) {
    m.col_cost[j]=cost(rng);
    for (int i=0;i<rows;++i) if ((rng()%2)!=0 || i==j%rows) {
      m.a_index.push_back(i); m.a_value.push_back(coef(rng));
    }
    m.a_start.push_back(m.a_index.size());
  }
  HighsLpBackend kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  compareSparse(kernel,reference,"path bootstrap");
  auto step=[&](const char* label) {
    const int j=rng()%cols; const double lo=0, up=1+(rng()%4);
    kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
    compareSparse(kernel,reference,label);
  };
  LpBasis b, P, Q;
  for (int k=0;k<3;++k) { step("path prefix"); kernel.getBasis(b); }
  step("path P"); kernel.getBasis(P);
  step("path Q"); kernel.getBasis(Q);
  for (int dive=0;dive<60;++dive) {
    kernel.setBasis(Q);
    for (int k=0;k<4;++k) { step("path dive"); kernel.getBasis(b); }
  }
  const auto& s=kernel.pinNodeStats();
  const auto tag=s.sparse_hit_tag;
  kernel.setBasis(P);
  compareSparse(kernel,reference,"path restore P");
  if (path) check(s.sparse_hit_tag==tag+1,"ancestor checkpoint protected");
  else check(s.sparse_hit_tag==tag,"ancestor evicted without the path class");
#ifndef _WIN32
  unsetenv("HBS_PIN_CACHE_PATH");
#endif
}

// Plunge tier (M4d): the first record after a far restore (a checkpoint
// more than 64 records old, or a cold start) is the plunge start the tree
// reinstalls when the plunge ends; it survives a 200-record dive.  Plain
// LRU (HBS_PIN_CACHE_POLICY=lru) evicts it.  Answers checked against native.
void sparseCachePlunge(bool lru) {
  EngineEnvironment environment("sparse");
#ifndef _WIN32
  if (lru) setenv("HBS_PIN_CACHE_POLICY","lru",1); else unsetenv("HBS_PIN_CACHE_POLICY");
#else
  if (lru) return;
#endif
  std::mt19937 rng(20261023);
  const int rows=6, cols=18;
  std::uniform_real_distribution<double> coef(0.1,1), cost(0.1,2);
  LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
  m.col_lower.assign(cols,0); m.col_upper.assign(cols,4);
  m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
  m.col_cost.resize(cols); m.a_start.push_back(0);
  for (int j=0;j<cols;++j) {
    m.col_cost[j]=cost(rng);
    for (int i=0;i<rows;++i) if ((rng()%2)!=0 || i==j%rows) {
      m.a_index.push_back(i); m.a_value.push_back(coef(rng));
    }
    m.a_start.push_back(m.a_index.size());
  }
  HighsLpBackend kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  compareSparse(kernel,reference,"plunge bootstrap");
  auto step=[&](const char* label) {
    const int j=rng()%cols; const double lo=0, up=1+(rng()%4);
    kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
    compareSparse(kernel,reference,label);
  };
  LpBasis b, old, R;
  step("plunge first"); kernel.getBasis(b);
  step("plunge old"); kernel.getBasis(old);
  for (int k=0;k<100;++k) { step("plunge filler"); kernel.getBasis(b); }
  kernel.setBasis(old);  // 100 records back: a far restore
  step("plunge start"); kernel.getBasis(R);
  for (int k=0;k<200;++k) { step("plunge dive"); kernel.getBasis(b); }
  const auto& s=kernel.pinNodeStats();
  const auto tag=s.sparse_hit_tag;
  kernel.setBasis(R);
  compareSparse(kernel,reference,"plunge restore");
  if (lru) check(s.sparse_hit_tag==tag,"plain LRU evicts the plunge start");
  else check(s.sparse_hit_tag==tag+1,"plunge start protected");
#ifndef _WIN32
  unsetenv("HBS_PIN_CACHE_POLICY");
#endif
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
  for (const char* engine:{"auto","packed","revised","sparse","invalid"}) {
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
// R6 cleanup lane, HBS_PIN_CLEANUP_SECONDARY=1: min l1 + l2 s.t.
// l1 + l2 - l3 = 1, l2 - l4 = 0 (feastol-widened, as the cleanup builds
// them), l >= 0, l3 <= 5.  The start basis (l2, l4 basic) is min-gap optimal
// at the lambda-heavy vertex (0, 1, 0, 1) of the face l1 + l2 = 1, l3 = 0;
// the second stage must return its minimum-mass vertex (1, 0, 0, 0) and keep
// the primary objective.
void cleanupSecondary() {
  for (const int mode : {0, 1}) {
    setenv("HBS_PIN_CLEANUP_SECONDARY", mode ? "1" : "0", 1);
    HighsLpBackend b;
    b.enablePinNodeLp(true);
    b.enablePinCleanup(true);
    LpSettings settings; settings.method=LpMethod::kDualSimplex;
    settings.presolve=LpToggle::kOff; settings.threads=LpThreads::kSerial;
    settings.iteration_limit=10000;
    check(b.configure(settings)!=LpReturn::kError,"secondary configure");
    LpModel m;
    m.num_col=4; m.num_row=2;
    m.col_cost={1,1,0,0};
    m.col_lower={0,0,0,0}; m.col_upper={kLpInf,kLpInf,5,kLpInf};
    m.row_lower={1-1e-6,-1e-6}; m.row_upper={1+1e-6,1e-6};
    m.a_start={0,1,3,4,5}; m.a_index={0,0,1,0,1}; m.a_value={1,1,1,-1,-1};
    check(b.loadModel(m)!=LpReturn::kError,"secondary load");
    LpBasis basis; basis.valid=true; basis.exact=true;
    basis.col_status={LpBasisStatus::kLower,LpBasisStatus::kBasic,LpBasisStatus::kLower,LpBasisStatus::kBasic};
    basis.row_status={LpBasisStatus::kLower,LpBasisStatus::kLower};
    check(b.setBasis(basis)!=LpReturn::kError,"secondary basis");
    LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff;
    r.hints=kLpHintBilevelCleanup;
    LpSolveResult result;
    check(b.solve(r,result)!=LpReturn::kError,"secondary solve");
    check(result.status==LpStatus::kOptimal,"secondary status");
    check(std::fabs(result.objective-1)<=2e-6,"secondary objective");
    check(b.pinCleanupStats().answered==1,"secondary answered by the lane");
    const std::vector<double> x=b.colValues();
    check(std::fabs(x[0]+x[1]-1)<=2e-6 && std::fabs(x[2])<=1e-9,"secondary keeps the primary optimum");
    if (mode==0) {
      check(std::fabs(x[1]-1)<=2e-6 && std::fabs(x[3]-1)<=3e-6,"secondary off: start vertex kept");
    } else {
      check(b.pinCleanupStats().sec_accepted==1,"secondary accepted");
      check(std::fabs(x[1])<=2e-6 && std::fabs(x[3])<=2e-6 && std::fabs(x[0]-1)<=2e-6,"secondary: minimum-mass vertex");
      // The next warm solve sends the model's bounds and costs back: with
      // l1 at cost 3 the optimum moves to (0, 1, 0, 1), objective 1; with the
      // mass costs left on l3, l4 it would stay at l1 = 1 (objective 3).
      const LpIndex j0=0; const double c3=3;
      check(b.changeColCosts(1,&j0,&c3)!=LpReturn::kError,"secondary cost edit");
      result=LpSolveResult();
      check(b.solve(r,result)!=LpReturn::kError,"secondary re-solve");
      check(result.status==LpStatus::kOptimal && std::fabs(result.objective-1)<=2e-6,"secondary re-solve objective");
      const std::vector<double> x2=b.colValues();
      check(std::fabs(x2[0])<=1e-9 && std::fabs(x2[1]-1)<=2e-6,"secondary re-solve point");
      check(b.pinCleanupStats().sec_accepted==2,"secondary accepted twice");
    }
  }
  unsetenv("HBS_PIN_CLEANUP_SECONDARY");
}
// The neutral route surface (LpSolverInterface: LpSolveResult::route,
// saveIterateForHints / hintedIterateSaved / leaveHintedRoute), exercised
// through the base class only, as the MIP relaxation uses it; plus clone()
// carrying the engine switches and a native backend answering nothing.
void neutralRoutes() {
  const uint32_t probe = kLpHintComplProbe | kLpHintBilevelPairTree;
  std::unique_ptr<LpSolverInterface> lp = createLpSolver(LpBackendKind::kHiGHS);
  check(lp != nullptr, "routes: create");
  HighsLpBackend* hb = HighsLpBackend::from(lp.get());  // set-up only
  setup(*hb, smallModel(), true);
  HighsLpBackend reference;
  setup(reference, smallModel(), false);
  LpSolveRequest request; request.method = LpMethod::kDualSimplex;
  request.presolve = LpToggle::kOff;
  LpSolveResult res, ref;
  check(lp->solve(request, res) != LpReturn::kError &&
        res.status == LpStatus::kOptimal && res.route == LpSolveRoute::kStandard,
        "routes: unhinted solve is standard");
  check(reference.solve(request, ref) != LpReturn::kError, "routes: reference");
  check(lp->saveIterateForHints(kLpHintNone) == LpReturn::kWarning &&
        !lp->hintedIterateSaved(), "routes: no route for no hints");
  check(lp->saveIterateForHints(probe) == LpReturn::kOk && lp->hintedIterateSaved(),
        "routes: probe checkpoint held by the engine");
  const LpIndex col = 0; const double lo = 1.5, up = 10;
  lp->changeColBounds(1, &col, &lo, &up);
  reference.changeColBounds(1, &col, &lo, &up);
  request.hints = probe;
  check(lp->solve(request, res) != LpReturn::kError &&
        res.route == LpSolveRoute::kSpecialised, "routes: hinted solve answered by the engine");
  check(reference.solve(request, ref) != LpReturn::kError &&
        res.status == ref.status && std::abs(res.objective - ref.objective) < 1e-7,
        "routes: engine answer matches native");
  check(lp->restoreIterate() == LpReturn::kOk && lp->hintedIterateSaved(),
        "routes: restore keeps the checkpoint");
  check(lp->solve(request, res) != LpReturn::kError &&
        res.route == LpSolveRoute::kSpecialised &&
        std::abs(res.objective - ref.objective) < 1e-7, "routes: re-solve from the checkpoint");
  lp->leaveHintedRoute();
  request.hints = kLpHintNone;
  check(lp->solve(request, res) != LpReturn::kError && res.route == LpSolveRoute::kStandard &&
        res.status == LpStatus::kOptimal && std::abs(res.objective - ref.objective) < 1e-7,
        "routes: standard solve after leaving the route");
  check(lp->hintedIterateSaved(), "routes: checkpoint survives leaving the route");
  // clone: same switches (cleanup lane off carries), no checkpoint
  hb->enablePinCleanup(false);
  std::unique_ptr<LpSolverInterface> copy = lp->clone();
  check(copy != nullptr && !copy->hintedIterateSaved(), "routes: clone has no checkpoint");
  request.hints = kLpHintBilevelCleanup;
  check(copy->solve(request, res) != LpReturn::kError && res.route == LpSolveRoute::kStandard &&
        std::abs(res.objective - ref.objective) < 1e-7, "routes: clone keeps the cleanup lane off");
  request.hints = probe;
  check(copy->solve(request, res) != LpReturn::kError && res.status == LpStatus::kOptimal,
        "routes: clone solves hinted requests");
  // a backend whose engine is off answers everything with its standard solver
  HighsLpBackend native;
  setup(native, smallModel(), false);
  check(native.solve(request, res) != LpReturn::kError && res.route == LpSolveRoute::kStandard,
        "routes: native backend is standard");
  check(native.saveIterateForHints(probe) == LpReturn::kWarning && !native.hintedIterateSaved(),
        "routes: native backend saves no hinted checkpoint");
  native.leaveHintedRoute();  // no-op
  if (lpBackendAvailable(LpBackendKind::kHiGHSUpstream)) {
    std::unique_ptr<LpSolverInterface> up = createLpSolver(LpBackendKind::kHiGHSUpstream);
    check(up != nullptr && up->loadModel(smallModel()) != LpReturn::kError, "routes: upstream load");
    check(up->solve(request, res) != LpReturn::kError && res.route == LpSolveRoute::kStandard,
          "routes: upstream is standard");
    check(up->saveIterateForHints(probe) == LpReturn::kWarning && !up->hintedIterateSaved(),
          "routes: upstream has no hinted route");
  }
}

int main(int argc,char** argv) {
  // Kernel cycle counters on for the reports (R4: off by default in the
  // solver); HBS_PIN_TIMERS=0 measures without them.
  {
    const char* e = std::getenv("HBS_PIN_TIMERS");
    pinlp::setPinTimers(e == nullptr || std::atoi(e) != 0);
  }
  if (argc>1 && std::string(argv[1])=="--benchmark") {
    denseSequence(argc>2 ? std::stoi(argv[2]) : 80,argc>3 ? std::stoi(argv[3]) : 1000,true);
  } else {
    {
      // The packed prototype's certificate and pivot-count controls.
      EngineEnvironment environment("packed");
      scenarios(); fixedRelease(); finiteIterations(); iterationOverride();
    }
    {
      EngineEnvironment environment("revised");
      revisedAdapter();
    }
    sparseScenarios(); sparseRandomSequences(); sparseSharedSnapshots(); sparseWorkCharge();
    sparseCacheTiers(false); sparseCacheTiers(true); sparseCachePath(true); sparseCachePath(false);
    sparseCachePlunge(false); sparseCachePlunge(true);
    EngineEnvironment environment("auto");
    rawObjectiveEscape(); routingHints(); neutralRoutes(); cleanupSecondary(); engineSelector(); packedHarris(); revisedDevex(); testPinNodeCsrPricing(); testPinNodeAnchorProducts();
    denseSequence(12,80,false); denseSequence(13,80,false);
    std::cout<<"Pin-node LP tests passed\n";
  }
}
