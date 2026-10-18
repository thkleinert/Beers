// Exact-support CSR/dense pricing controls for the independent warm kernel.
#include "lp_iface/PinNodeRevisedLp.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void check(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}
LpModel modelWithRows(int m, int n, bool dense, bool empty = false) {
  LpModel model;
  model.num_row=m; model.num_col=n;
  model.col_cost.assign(n,0); model.col_lower.assign(n,0);
  model.col_upper.assign(n,kLpInf);
  model.row_lower.assign(m,-kLpInf); model.row_upper.assign(m,kLpInf);
  model.a_start.push_back(0);
  for (int j=0;j<n;++j) {
    // Descending CSC row indices also check that sorted input is unnecessary.
    for (int i=m-1;i>=0;--i) {
      if (empty || (!dense && !(i<m-1 && j<n/2) && !(i==m-1 && j==n-1))) continue;
      double a=0.125+0.0625*((i+7*j)%13);
      if (i==m-1 && j==n-1) a=1e-180;
      if (i==0 && j==n/2) a=-0.0;
      model.a_index.push_back(i); model.a_value.push_back(a);
      if (i==0 && j==0) {
        // Duplicate entries must stay algebraically present, including a
        // cancellation pair. No canonical CSC ordering is assumed.
        model.a_index.push_back(i); model.a_value.push_back(0.25);
        model.a_index.push_back(i); model.a_value.push_back(-0.25);
      }
    }
    model.a_start.push_back(int(model.a_value.size()));
  }
  return model;
}
PinNodeRevisedLp seed(const LpModel& model) {
  LpBasis basis; basis.valid=true;
  basis.col_status.assign(model.num_col,LpBasisStatus::kLower);
  basis.row_status.assign(model.num_row,LpBasisStatus::kBasic);
  std::vector<LpIndex> header(model.num_row);
  for (int i=0;i<model.num_row;++i) header[i]=model.num_col+i;
  PinNodeRevisedLp revised;
  check(revised.initialize(model,basis,header.data(),
        std::vector<double>(model.num_col,0),std::vector<double>(model.num_row,0),
        std::vector<double>(model.num_col,0),std::vector<double>(model.num_row,0),
        1e-7,1e-7),"logical basis seed");
  return revised;
}
void product(PinNodeRevisedLp& revised, const LpModel& model,
             const std::vector<double>& inverse) {
  const auto csr=revised.pricedCsrEntries(),dense=revised.pricedDenseEntries();
  const auto candidate=revised.pricedCandidateCsrEntries(),full=revised.pricedFullEntries();
  const auto scalls=revised.csrPricingCalls(),dcalls=revised.densePricingCalls();
  const auto nnz=revised.pricedRowNonzeros(),positions=revised.pricedRowPositions();
  const auto pivots=revised.pivots(),factors=revised.factorizations();
  const auto primal=revised.colValues(),dual=revised.colDuals();
  LpBasis before; revised.getBasis(before);
  std::vector<double> row;
  check(revised.priceForTesting(inverse,row),"finite pricing product");
  LpCount work=0;
  for (int j=0;j<model.num_col;++j) {
    double expected=0,magnitude=0;
    for (int p=model.a_start[j];p<model.a_start[j+1];++p) {
      const double a=model.a_value[p],x=inverse[model.a_index[p]];
      const double term=a*x;
      expected+=term; magnitude+=std::abs(term);
      if (a!=0 && x!=0) ++work;
    }
    check(std::abs(row[j]-expected)<=1e-12*magnitude+1e-300,
          "pricing equals original CSC with unsorted indices and duplicates");
    // A dropped tiny matrix coefficient would fail this relative check.
    if (inverse.back()==1 && j==model.num_col-1 &&
        std::count_if(inverse.begin(),inverse.end(),[](double x){return x!=0;})==1 &&
        expected!=0)
      check(row[j]==expected,"isolated tiny coefficient is retained exactly");
  }
  for (int i=0;i<model.num_row;++i)
    check(row[model.num_col+i]==inverse[i] && (inverse[i]!=0 ||
          std::signbit(row[model.num_col+i])==std::signbit(inverse[i])),
          "logical copy preserves signed zero");
  const LpCount volume=LpCount(model.num_row)*model.num_col;
  const bool sparse=work<=volume/4;
  const auto nonzeros=std::count_if(inverse.begin(),inverse.end(),[](double x){return x!=0;});
  check(revised.pricedCsrEntries()-csr==(sparse?work:0) &&
        revised.pricedDenseEntries()-dense==(sparse?0:volume) &&
        revised.pricedCandidateCsrEntries()-candidate==work &&
        revised.pricedFullEntries()-full==volume &&
        revised.csrPricingCalls()-scalls==(sparse?1:0) &&
        revised.densePricingCalls()-dcalls==(sparse?0:1) &&
        revised.pricedRowNonzeros()-nnz==nonzeros &&
        revised.pricedRowPositions()-positions==model.num_row,
        "entry traffic and adaptive route counters");
  check(revised.pricedTileEntries()==0,"retired panel counter stays zero");
  check(revised.colValues()==primal && revised.colDuals()==dual &&
        revised.sameBasis(before) && revised.pivots()==pivots &&
        revised.factorizations()==factors && revised.factorsUsable(),
        "product changes only diagnostics and output");
}
void controls() {
  for (bool dense:{false,true}) {
    const auto model=modelWithRows(129,257,dense);
    auto revised=seed(model);
    std::vector<std::vector<double>> inverse(6,std::vector<double>(129,0));
    for (int i=0;i<129;++i) inverse[0][i]=(i%2?-1.0:1.0)*(1+0.1*(i%3));
    inverse[1][128]=1;
    inverse[2][0]=1e-150;
    inverse[3][64]=-0.0;
    inverse[4][0]=1; inverse[4][128]=1e-150;
    inverse[5][0]=1; inverse[5][64]=-1;
    for (const auto& x:inverse) product(revised,model,x);
    check(revised.csrPricingCalls()>0 && revised.densePricingCalls()>0,
          "both CSR and dense paths actually fired");
    auto checkpoint=revised;
    const auto count=checkpoint.pricedCandidateCsrEntries();
    product(revised,model,inverse[0]);
    check(checkpoint.pricedCandidateCsrEntries()==count &&
          checkpoint.bytes()==revised.bytes(),"checkpoint shares immutable CSR but not counters");
    product(checkpoint,model,inverse[2]);
  }
  auto empty=modelWithRows(3,5,false,true);
  auto empty_solver=seed(empty);
  product(empty_solver,empty,std::vector<double>(3,1));
  check(empty_solver.pricedCsrEntries()==0,"empty CSR visits no coefficients");

  // Exactly 1/4 is CSR; one additional active row crosses to full GEMV.
  auto boundary=modelWithRows(4,8,true);
  // Remove exceptional entries, leaving exactly 8 coefficients per row.
  boundary.a_start.clear(); boundary.a_index.clear(); boundary.a_value.clear();
  boundary.a_start.push_back(0);
  for (int j=0;j<8;++j) {
    for (int i=0;i<4;++i) {boundary.a_index.push_back(i);boundary.a_value.push_back(1);}
    boundary.a_start.push_back(int(boundary.a_value.size()));
  }
  auto threshold=seed(boundary);
  product(threshold,boundary,{1,0,0,0});
  product(threshold,boundary,{1,1,0,0});
  check(threshold.csrPricingCalls()==1 && threshold.densePricingCalls()==1,
        "1/4 crossover boundary is covered");
}
}
void testPinNodeCsrPricing() {
  if (!PinNodeRevisedLp::available()) return;
  controls();
}
