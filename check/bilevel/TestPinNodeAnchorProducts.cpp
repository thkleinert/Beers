// Independent full-basis controls for sparse/dense anchor products.
#include "lp_iface/PinNodeRevisedLp.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#if defined(HBS_PIN_NODE_TEST_REVISED)
extern "C" {
void dgetrf_(const int*,const int*,double*,const int*,int*,int*);
void dgetrs_(const char*,const int*,const int*,const double*,const int*,
             const int*,double*,const int*,int*);
}
namespace {
void check(bool ok,const char* message) {
  if (!ok) throw std::runtime_error(message);
}
void controls() {
  const int m=8,n=7,k=4,nrhs=1;
  LpModel model; model.num_col=n; model.num_row=m;
  model.col_cost.assign(n,0); model.col_lower.assign(n,0);
  model.col_upper.assign(n,kLpInf);
  model.row_lower.assign(m,-kLpInf); model.row_upper.assign(m,kLpInf);
  std::vector<double> a(m*n,0);
  for (int j=0;j<k;++j) {
    a[j*m+(j+1)%k]=1;
    for (int i=k;i<m;++i) a[j*m+i]=0.125*(1+(i+3*j)%7);
  }
  for (int i=0;i<m;++i) a[4*m+i]=0.5;
  a[5*m+2]=1e-150; // sparse tiny FTRAN input must not be dropped
  a[6*m+5]=1e-180; // zero structural solution, unchanged logical residual
  model.a_start.push_back(0);
  for (int j=0;j<n;++j) {
    for (int i=0;i<m;++i) if (a[j*m+i]!=0) {
      model.a_index.push_back(i);model.a_value.push_back(a[j*m+i]);
    }
    model.a_start.push_back(int(model.a_value.size()));
  }
  std::vector<int> header={n+5,0,n+4,1,n+7,2,n+6,3};
  LpBasis basis; basis.valid=true;
  basis.col_status.assign(n,LpBasisStatus::kLower);
  for (int j=0;j<k;++j) basis.col_status[j]=LpBasisStatus::kBasic;
  basis.row_status.assign(m,LpBasisStatus::kZero);
  for (int i=k;i<m;++i) basis.row_status[i]=LpBasisStatus::kBasic;
  PinNodeRevisedLp revised;
  check(revised.initialize(model,basis,header.data(),std::vector<double>(n,0),
        std::vector<double>(m,0),std::vector<double>(n,0),std::vector<double>(m,0),
        1e-7,1e-7),"mixed anchor seed");
  check(revised.anchorRank()==k && revised.factorLowerNonzeros()==0 &&
        revised.factorUpperNonzeros()==k && revised.factorLowerPositions()==6 &&
        revised.factorUpperPositions()==10,"exact LU fill counters with row pivoting");
  // Independent full m by m basis factor, rather than the engine's k by k minor.
  std::vector<double> factor(m*m,0);
  for (int j=0;j<m;++j) {
    if (header[j]<n) std::copy(&a[header[j]*m],&a[(header[j]+1)*m],&factor[j*m]);
    else factor[j*m+header[j]-n]=1;
  }
  std::vector<int> ipiv(m);int info=0;
  dgetrf_(&m,&m,factor.data(),&m,ipiv.data(),&info);
  check(info==0,"full reference factor");
  std::vector<double> got(m),expected(m);
  const char transpose='T',normal='N';
  for (int count=1;count<=m;++count) {
    const int r=count%m; // initialize already cached r=0; exercise all rows afresh
    std::fill(expected.begin(),expected.end(),0);expected[r]=1;
    dgetrs_(&transpose,&m,&nrhs,factor.data(),&m,ipiv.data(),expected.data(),&m,&info);
    check(info==0 && revised.inverseRow(r,got.data()),"checked BTRAN export");
    for (int i=0;i<m;++i)
      check(std::abs(got[i]-expected[i])<=1e-12*std::abs(expected[i])+1e-300,
            "BTRAN agrees with independent full basis solve");
  }
  for (int j=0;j<n;++j) {
    std::copy(&a[j*m],&a[(j+1)*m],expected.begin());
    dgetrs_(&normal,&m,&nrhs,factor.data(),&m,ipiv.data(),expected.data(),&m,&info);
    check(info==0 && revised.tableauColumn(j,got.data()),"checked FTRAN export");
    for (int i=0;i<m;++i)
      check(std::abs(got[i]-expected[i])<=1e-12*std::abs(expected[i])+1e-300,
            "FTRAN agrees with full basis solve including tiny inputs");
  }
  check(revised.anchorProductSparseCalls(true)>0 &&
        revised.anchorProductEntries(true)<revised.anchorProductFullEntries(true),
        "BTRAN exact logical support skips dense slots");
  check(revised.anchorProductSparseCalls(false)>0 &&
        revised.anchorProductDenseCalls(false)>0 &&
        revised.anchorProductEntries(false)<revised.anchorProductFullEntries(false),
        "FTRAN sparse and dense routes fire");
  const auto snapshot=revised;
  const auto count=snapshot.anchorProductInputPositions(false);
  // Force a noncached product in the mutable copy.
  check(revised.tableauColumn(0,got.data()),"copied solver remains usable");
  check(snapshot.anchorProductInputPositions(false)==count &&
        snapshot.bytes()==revised.bytes(),"snapshot counters and fixed scratch remain independent");
}
void denseBtranAfterEtas() {
  const int m=8,n=7,k=4,nrhs=1;
  LpModel model; model.num_col=n; model.num_row=m;
  model.col_cost.assign(n,0);model.col_lower.assign(n,0);model.col_upper.assign(n,kLpInf);
  model.row_lower.assign(m,-kLpInf);model.row_upper.assign(m,kLpInf);
  std::vector<double> a(m*n,0);
  for(int j=0;j<k;++j) a[j*m+(j+1)%k]=1;
  for(int j=k;j<n;++j)
    for(int i=k;i<m;++i) a[j*m+i]=(i==j ? 4 : 1);
  model.a_start.push_back(0);
  for(int j=0;j<n;++j) {
    for(int i=0;i<m;++i) if(a[j*m+i]!=0) {model.a_index.push_back(i);model.a_value.push_back(a[j*m+i]);}
    model.a_start.push_back(int(model.a_value.size()));
  }
  const std::vector<int> header={n+5,0,n+4,1,n+7,2,n+6,3};
  LpBasis basis;basis.valid=true;basis.col_status.assign(n,LpBasisStatus::kLower);
  for(int j=0;j<k;++j) basis.col_status[j]=LpBasisStatus::kBasic;
  basis.row_status.assign(m,LpBasisStatus::kZero);
  for(int i=k;i<m;++i) basis.row_status[i]=LpBasisStatus::kBasic;
  PinNodeRevisedLp revised;
  check(revised.initialize(model,basis,header.data(),std::vector<double>(n,0),
        std::vector<double>(m,0),std::vector<double>(n,0),std::vector<double>(m,0),
        1e-7,1e-7),"eta mixed anchor seed");
  LpSolveRequest request;LpSolveResult result;
  for(int i=k;i<n;++i) {
    model.row_lower[i]=1+0.5*(i-k);
    check(revised.repair(model.col_lower.data(),model.col_upper.data(),model.row_lower.data(),
          model.row_upper.data(),request,result),"eta logical-to-structural pivot");
  }
  check(revised.pivots()==3 && revised.factorizations()==1,
        "dense BTRAN control retains three etas on original anchor");
  std::vector<double> factor(m*m,0),got(m),expected(m);
  for(int j=0;j<m;++j) {
    const int variable=revised.header()[j];
    if(variable<n) std::copy(&a[variable*m],&a[(variable+1)*m],&factor[j*m]);
    else factor[j*m+variable-n]=1;
  }
  std::vector<int> ipiv(m);int info=0;
  dgetrf_(&m,&m,factor.data(),&m,ipiv.data(),&info);
  check(info==0,"full post-eta reference basis factor");
  const auto dense_before=revised.anchorProductDenseCalls(true);
  const char transpose='T',normal='N';
  expected[4]=1;
  dgetrs_(&transpose,&m,&nrhs,factor.data(),&m,ipiv.data(),expected.data(),&m,&info);
  check(info==0 && revised.inverseRow(4,got.data()),"post-eta checked inverse export");
  for(int i=0;i<m;++i)
    check(std::abs(got[i]-expected[i])<=1e-12*(1+std::abs(expected[i])),
          "dense post-eta BTRAN equals independent full-basis solve");
  check(revised.anchorProductDenseCalls(true)>dense_before,
        "dense known-logical BTRAN route actually fires after eta chain");
  for(int j=0;j<n;++j) {
    std::copy(&a[j*m],&a[(j+1)*m],expected.begin());
    dgetrs_(&normal,&m,&nrhs,factor.data(),&m,ipiv.data(),expected.data(),&m,&info);
    check(info==0 && revised.tableauColumn(j,got.data()),"post-eta checked column export");
    for(int i=0;i<m;++i)
      check(std::abs(got[i]-expected[i])<=1e-12*(1+std::abs(expected[i])),
            "post-eta FTRAN equals independent full-basis solve");
  }
}

}
#endif
void testPinNodeAnchorProducts() {
#if defined(HBS_PIN_NODE_TEST_REVISED)
  check(PinNodeRevisedLp::available(),"serial LAPACK anchor products must be available");
  controls();denseBtranAfterEtas();
#endif
}
