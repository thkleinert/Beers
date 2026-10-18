#include "lp_iface/PinNodeLp.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace {
double squaredNorm(const double* values, int count) {
  // Independent recurrences permit SIMD without reassociating a single
  // reduction or requiring fast-math. Pairwise combination is explicit.
  double sum0=0, sum1=0, sum2=0, sum3=0;
  int i=0;
  for (;i+4<=count;i+=4) {
    sum0+=values[i]*values[i];
    sum1+=values[i+1]*values[i+1];
    sum2+=values[i+2]*values[i+2];
    sum3+=values[i+3]*values[i+3];
  }
  for (;i<count;++i) sum0+=values[i]*values[i];
  return (sum0+sum1)+(sum2+sum3);
}

double inversePowerOfTwo(double maximum) {
  if (maximum == 0) return 1;
  int exponent;
  std::frexp(maximum, &exponent);
  return std::ldexp(1.0, std::max(-30, std::min(30, -exponent)));
}
}

bool PinNodeLp::initialize(const LpModel& model, const LpBasis& basis,
                          const LpIndex* header,
                          const std::vector<double>& inverse,
                          const std::vector<double>& col_value,
                          const std::vector<double>& row_value,
                          const std::vector<double>& col_dual,
                          const std::vector<double>& row_dual,
                          double primal_tol, double dual_tol, double seconds,
                          const std::atomic<bool>* interrupt) {
  const auto seed_start=std::chrono::steady_clock::now();
  n_ = model.num_col; m_ = model.num_row; total_ = n_+m_;
  if (m_ <= 0 || n_ <= 0 || m_ > 1500 || total_ > 12000 ||
      size_t(m_)*total_ > 512*1024 || !basis.valid || !header ||
      inverse.size() != size_t(m_)*m_ || col_value.size() != size_t(n_) ||
      row_value.size() != size_t(m_) || col_dual.size() != size_t(n_) ||
      row_dual.size() != size_t(m_)) return false;
  model_.reset(new LpModel(model)); sense_ = model.sense == LpSense::kMinimize ? 1 : -1;
  primal_tol_ = primal_tol; dual_tol_ = dual_tol;
  factors_usable_=true; verified_rows_.assign(m_,false);
  basic_.assign(header, header+m_); position_.assign(total_, -1);
  status_.assign(total_, 0); value_.resize(total_); dual_.resize(total_);
  lower_.resize(total_); upper_.resize(total_); weights_.assign(total_, 1);
  pivot_scale_.assign(total_, 1);
  std::vector<double> row_max(m_, 0), row_scale(m_);
  for (int j=0;j<n_;++j)
    for (int k=model.a_start[j];k<model.a_start[j+1];++k) {
      if (!std::isfinite(model.a_value[k])) return false;
      const int i=model.a_index[k];
      row_max[i]=std::max(row_max[i],std::abs(model.a_value[k]));
    }
  for (int i=0;i<m_;++i) {
    row_scale[i]=inversePowerOfTwo(row_max[i]);
    pivot_scale_[n_+i]=1.0/row_scale[i];
  }
  for (int j=0;j<n_;++j) {
    double maximum=0;
    for (int k=model.a_start[j];k<model.a_start[j+1];++k)
      maximum=std::max(maximum,row_scale[model.a_index[k]]*std::abs(model.a_value[k]));
    pivot_scale_[j]=inversePowerOfTwo(maximum);
  }
  operations_+=2.0*model.a_value.size()+m_+n_;
  tableau_.reset(new std::vector<double>(size_t(m_)*total_, 0));
  col_value_.resize(n_); col_dual_.resize(n_);
  row_value_.resize(m_); row_dual_.resize(m_); published_weights_.resize(m_);
  for (int i=0; i<m_; ++i) {
    if ((interrupt && interrupt->load(std::memory_order_relaxed)) ||
        std::chrono::duration<double>(std::chrono::steady_clock::now()-seed_start).count()>=seconds) return false;
    if (basic_[i] < 0 || basic_[i] >= total_ || position_[basic_[i]] >= 0)
      return false;
    position_[basic_[i]] = i;
    double* row = tableau_->data()+size_t(i)*total_;
    const double* inv = &inverse[size_t(i)*m_];
    std::copy(inv,inv+m_,row+n_);
    const double norm=squaredNorm(inv,m_);
    if (!std::isfinite(norm)) return false;
    weights_[basic_[i]] = std::max(norm, 1e-12);
    for (int j=0; j<n_; ++j) {
      double sum=0;
      for (int k=model.a_start[j]; k<model.a_start[j+1]; ++k)
        sum += inv[model.a_index[k]]*model.a_value[k];
      row[j]=sum;
    }
  }
  operations_ += double(m_)*(model.a_value.size()+m_);
  size_t nonzero=0;
  for (double x: *tableau_) { if (!std::isfinite(x)) return false; nonzero+=std::abs(x)>1e-12; }
  density_=double(nonzero)/tableau_->size();
  for (int j=0; j<total_; ++j) {
    value_[j]=j<n_ ? col_value[j] : -row_value[j-n_];
    dual_[j]=sense_*(j<n_ ? col_dual[j] : -row_dual[j-n_]);
    lower_[j]=j<n_ ? model.col_lower[j] : -model.row_upper[j-n_];
    upper_[j]=j<n_ ? model.col_upper[j] : -model.row_lower[j-n_];
    LpBasisStatus s=j<n_ ? basis.col_status[j] : basis.row_status[j-n_];
    status_[j]=s==LpBasisStatus::kBasic ? 2 : s==LpBasisStatus::kLower ? -1 : s==LpBasisStatus::kUpper ? 1 : 0;
    if (j>=n_ && status_[j]!=2) status_[j]=-status_[j];
    if ((position_[j]>=0)!=(status_[j]==2)) return false;
  }
  // A basis inverse is accepted only if its basic columns are identity.
  for (int i=0;i<m_;++i)
    for (int k=0;k<m_;++k)
      if (std::abs(tableauEntry(i,basic_[k])-(i==k))>1e-7) return false;
  LpSolveResult check;
  return verify(check);
}

int PinNodeLp::move(int j) const {
  if (lower_[j]==upper_[j]) return 0;
  if (status_[j]==-1) return 1;
  if (status_[j]==1) return -1;
  return 0;
}

bool PinNodeLp::repair(const double* col_lower, const double* col_upper,
                       const double* row_lower, const double* row_upper,
                       const LpSolveRequest& request, LpSolveResult& result) {
  const auto start=std::chrono::steady_clock::now();
  last_decline_=kNone;
  if (!factors_usable_) return fail(kFactors);
  bool values_changed=false;
  const LpCount pivot_start=pivots_;
  // A finite-work request uses the owner backend, whose accounting and
  // interruption machinery cover the whole request including fallback.
  if (request.work_limit<kLpInf || request.work_deadline<kLpInf ||
      request.iteration_limit==0 || request.time_limit<=0) return fail(kLimit);
  for (int j=0;j<total_;++j) {
    lower_[j]=j<n_ ? col_lower[j] : -row_upper[j-n_];
    upper_[j]=j<n_ ? col_upper[j] : -row_lower[j-n_];
    if (lower_[j]>upper_[j]) return fail(kBounds);
    if (position_[j]>=0) continue;
    double next=value_[j];
    // Choose a dual-feasible bound. Fixed variables impose no dual sign.
    if (lower_[j]==upper_[j]) { next=lower_[j]; status_[j]=-1; }
    else if (dual_[j]>dual_tol_) {
      if (!finiteLower(lower_[j])) return fail(kDual);
      next=lower_[j]; status_[j]=-1;
    } else if (dual_[j]<-dual_tol_) {
      if (!finiteUpper(upper_[j])) return fail(kDual);
      next=upper_[j]; status_[j]=1;
    } else if (status_[j]==-1 && finiteLower(lower_[j])) next=lower_[j];
    else if (status_[j]==1 && finiteUpper(upper_[j])) next=upper_[j];
    else if (finiteLower(lower_[j])) { next=lower_[j]; status_[j]=-1; }
    else if (finiteUpper(upper_[j])) { next=upper_[j]; status_[j]=1; }
    else { next=0; status_[j]=0; }
    double delta=next-value_[j];
    if (delta!=0) {
      values_changed=true;
      for (int i=0;i<m_;++i) value_[basic_[i]]-=tableauEntry(i,j)*delta;
      value_[j]=next; operations_+=m_;
    }
  }
  int degenerate=0;
  while (true) {
    if (request.interrupt && request.interrupt->load(std::memory_order_relaxed)) return fail(kLimit);
    if (std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count() >= request.time_limit) return fail(kLimit);
    int r=-1; double best=0, target=0, sign=0;
    for (int i=0;i<m_;++i) {
      int v=basic_[i];
      double infeas=lower_[v]-value_[v]; double s=1, t=lower_[v];
      if (value_[v]-upper_[v]>infeas) { infeas=value_[v]-upper_[v]; s=-1; t=upper_[v]; }
      // Persistent exact DSE norm from the logical portion of each tableau
      // row. Updating it during row elimination is virtually free.
      if (infeas>primal_tol_ && infeas*infeas/weights_[v]>best) {
        best=infeas*infeas/weights_[v]; r=i; target=t; sign=s;
      }
    }
    operations_+=m_;
    if (r<0) break;
    if (pivots_-pivot_start>=std::min<LpCount>(request.iteration_limit,256)) return fail(kPivotLimit);
    double* row=tableau_->data()+size_t(r)*total_;
    // Harris first pass relaxes reduced costs only in original units.
    // The second pass chooses the largest equilibrated pivot among exact
    // ratios within that step. S_j ranks candidates without changing the
    // ratio, the dual update, or the original-unit acceptance certificate.
    double relaxed_step=kLpInf;
    for (int j=0;j<total_;++j) {
      if (position_[j]>=0 || lower_[j]==upper_[j]) continue;
      int mv=move(j);
      // A free variable can enter in either direction if its reduced cost
      // is zero. A nonzero free reduced cost was refused above.
      double a=-sign*row[j];
      if (status_[j]==0) mv=a>0 ? 1 : -1;
      const double alpha=a*mv;
      if (alpha>1e-10)
        relaxed_step=std::min(relaxed_step,
            (std::max(0.0,dual_[j]*mv)+dual_tol_)/alpha);
    }
    int q=-1; double ratio=0, largest=0;
    for (int j=0;j<total_;++j) {
      if (position_[j]>=0 || lower_[j]==upper_[j]) continue;
      const double a=-sign*row[j];
      const int mv=status_[j]==0 ? (a>0 ? 1 : -1) : move(j);
      const double alpha=a*mv;
      if (alpha<=1e-10) continue;
      const double candidate=std::max(0.0,dual_[j]*mv)/alpha;
      const double normalized_pivot=std::abs(a)*pivot_scale_[j];
      if (!std::isfinite(normalized_pivot)) return fail(kNumerical);
      if (candidate<=relaxed_step && normalized_pivot>largest) {
        ratio=candidate; q=j; largest=normalized_pivot;
      }
    }
    operations_+=2.0*total_;
    // Infeasibility is deliberately left to the reference backend; this
    // prototype never exports a Farkas claim from a small tableau entry.
    if (q<0 || !std::isfinite(relaxed_step)) return fail(kRatio);
    makeTableauUnique();
    row=tableau_->data()+size_t(r)*total_;
    int p=basic_[r]; double pivot=row[q];
    double change=(value_[p]-target)/pivot;
    if (!std::isfinite(change)) return fail(kNumerical);
    double next=value_[q]+change;
    for (int i=0;i<m_;++i) value_[basic_[i]]-=tableauEntry(i,q)*change;
    value_[p]=target; value_[q]=next;
    double theta=dual_[q]/pivot;
    for (int j=0;j<total_;++j) dual_[j]-=theta*row[j];
    dual_[q]=0;
    const double inverse_pivot=1.0/pivot;
    for (int j=0;j<total_;++j) row[j]*=inverse_pivot;
    row[q]=1;
    const double row_norm=squaredNorm(row+n_,m_);
    if (!std::isfinite(row_norm)) return fail(kNumerical);
    weights_[q]=std::max(row_norm,1e-12);
    for (int i=0;i<m_;++i) {
      if (i==r) continue;
      double* other=tableau_->data()+size_t(i)*total_; double factor=other[q];
      if (factor!=0) {
        for (int j=0;j<total_;++j) other[j]-=factor*row[j];
        other[q]=0;
        const double norm=squaredNorm(other+n_,m_);
        if (!std::isfinite(norm)) return fail(kNumerical);
        weights_[basic_[i]]=std::max(norm,1e-12);
      }
    }
    operations_+=double(m_)*(total_+m_)+3*total_;
    std::fill(verified_rows_.begin(),verified_rows_.end(),false);
    basic_[r]=q; position_[q]=r; position_[p]=-1;
    status_[q]=2; status_[p]=sign>0 ? -1 : 1;
    ++pivots_;
    if (ratio<=1e-12) ++degenerate; else degenerate=0;
    if (degenerate>32) return fail(kDegenerate);
    if (pivots_>2048) return fail(kPivotLimit);
  }
  if (pivots_!=pivot_start) {
    bool finite=true;
    for (double x:*tableau_) finite &= std::isfinite(x);
    if (!finite) return fail(kNumerical);
    operations_+=tableau_->size();
  }
  if (!values_changed && pivots_==pivot_start) {
    if (!reuseCertificate(result)) return fail(kVerification);
  } else if (!verify(result)) return fail(kVerification);
  result.simplex_iterations=pivots_-pivot_start;
  result.ipm_iterations=0; result.crossover_iterations=0;
  return true;
}

bool PinNodeLp::verify(LpSolveResult& result) {
  ++full_verifications_;
  const auto start=std::chrono::steady_clock::now();
  // Recompute activities and reduced costs in original units, independent
  // of tableau arithmetic. The logical reduced costs encode pi=-d_z.
  std::fill(row_value_.begin(),row_value_.end(),0);
  for (int i=0;i<m_;++i) row_dual_[i]=-sense_*dual_[n_+i];
  double primal=0, dual_infeas=0, objective=model_->offset;
  for (int j=0;j<n_;++j) {
    double rc=model_->col_cost[j];
    col_value_[j]=value_[j]; objective+=model_->col_cost[j]*value_[j];
    for (int k=model_->a_start[j];k<model_->a_start[j+1];++k) {
      int i=model_->a_index[k]; double a=model_->a_value[k];
      row_value_[i]+=a*value_[j]; rc-=a*row_dual_[i];
    }
    col_dual_[j]=rc;
    double norm=1+std::abs(rc)+std::abs(dual_[j]);
    if (!std::isfinite(rc) || std::abs(sense_*rc-dual_[j])>dual_tol_*norm) return false;
  }
  for (int j=0;j<total_;++j) {
    if (!std::isfinite(value_[j]) || !std::isfinite(dual_[j])) return false;
    primal=std::max(primal,std::max(lower_[j]-value_[j],value_[j]-upper_[j]));
    double d=j<n_ ? sense_*col_dual_[j] : dual_[j];
    double infeas=0;
    if (position_[j]>=0 || status_[j]==0) infeas=std::abs(d);
    else if (lower_[j]!=upper_[j]) infeas=std::max(0.0,-d*move(j));
    dual_infeas=std::max(dual_infeas,infeas);
  }
  equation_residual_=0;
  for (int i=0;i<m_;++i) {
    if (!std::isfinite(row_value_[i])) return false;
    equation_residual_=std::max(equation_residual_,std::abs(row_value_[i]+value_[n_+i]));
    primal=std::max(primal,equation_residual_);
    // Evaluate bounds on independently accumulated row activities too.
    primal=std::max(primal,std::max(-upper_[n_+i]-row_value_[i],row_value_[i]+lower_[n_+i]));
  }
  operations_+=2*model_->a_value.size()+2*total_;
  verification_seconds_+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  if (primal>primal_tol_ || dual_infeas>dual_tol_ || !std::isfinite(objective)) return false;
  objective_=objective;
  verified_col_dual_=col_dual_;
  result.status=LpStatus::kOptimal; result.call_status=LpReturn::kOk;
  result.objective=objective; result.primal_status=LpSolutionStatus::kFeasible;
  result.dual_status=LpSolutionStatus::kFeasible; result.basis_valid=true;
  result.max_primal_infeasibility=primal;
  result.max_dual_infeasibility=dual_infeas;
  return true;
}

LpBasisStatus PinNodeLp::colStatus(int j) const {
  return status_[j]==2 ? LpBasisStatus::kBasic : status_[j]<0 ? LpBasisStatus::kLower : status_[j]>0 ? LpBasisStatus::kUpper : LpBasisStatus::kZero;
}
LpBasisStatus PinNodeLp::rowStatus(int i) const {
  int s=status_[n_+i];
  return s==2 ? LpBasisStatus::kBasic : s<0 ? LpBasisStatus::kUpper : s>0 ? LpBasisStatus::kLower : LpBasisStatus::kZero;
}
void PinNodeLp::getBasis(LpBasis& basis) const {
  basis.clear(); basis.valid=true; basis.exact=true;
  basis.col_status.resize(n_); basis.row_status.resize(m_);
  for (int j=0;j<n_;++j) basis.col_status[j]=colStatus(j);
  for (int i=0;i<m_;++i) basis.row_status[i]=rowStatus(i);
  basis.payload_backend=LpBackendKind::kHiGHS;
  basis.payload_values=weights_;
  // Unscaled row norms cannot be installed as scaled HiGHS weights.
  // A nonmatching generation makes the reference backend recompute them.
  basis.payload_tags[0]=-1; basis.payload_tags[1]=n_;
}
bool PinNodeLp::sameBasis(const LpBasis& basis) const {
  if (!basis.valid || basis.col_status.size()!=size_t(n_) || basis.row_status.size()!=size_t(m_)) return false;
  for (int j=0;j<n_;++j) if (basis.col_status[j]!=colStatus(j)) return false;
  for (int i=0;i<m_;++i) if (basis.row_status[i]!=rowStatus(i)) return false;
  return true;
}

const std::vector<double>& PinNodeLp::edgeWeights() const {
  for (int i=0;i<m_;++i) published_weights_[i]=weights_[basic_[i]];
  return published_weights_;
}

// Validate exported factors against the original matrix, independently of
// the tableau update. A queried inverse row satisfies u^T B=e_position.
bool PinNodeLp::verifyInverseRow(int row) const {
  if (!factors_usable_ || row<0 || row>=m_) return false;
  if (verified_rows_[row]) return true;
  const double* inverse=tableauRow(row)+n_;
  for (int k=0;k<m_;++k) {
    int v=basic_[k]; double sum=0, magnitude=0;
    if (v>=n_) { sum=inverse[v-n_]; magnitude=std::abs(sum); }
    else for (int p=model_->a_start[v];p<model_->a_start[v+1];++p) {
      double term=inverse[model_->a_index[p]]*model_->a_value[p];
      sum+=term; magnitude+=std::abs(term);
    }
    if (!std::isfinite(sum) || !std::isfinite(magnitude) ||
        std::abs(sum-(k==row))>1e-9*(1+magnitude)) {
      factors_usable_=false; return false;
    }
  }
  verified_rows_[row]=true; return true;
}
// A transformed column must satisfy B*w=A_column in original coordinates.
bool PinNodeLp::verifyTableauColumn(int col) const {
  if (!factors_usable_ || col<0 || col>=n_) return false;
  std::vector<double> residual(m_,0), magnitude(m_,0);
  for (int k=0;k<m_;++k) {
    double w=tableauEntry(k,col); int v=basic_[k];
    if (v>=n_) { residual[v-n_]+=w; magnitude[v-n_]+=std::abs(w); }
    else for (int p=model_->a_start[v];p<model_->a_start[v+1];++p) {
      int i=model_->a_index[p]; double term=model_->a_value[p]*w;
      residual[i]+=term; magnitude[i]+=std::abs(term);
    }
  }
  for (int p=model_->a_start[col];p<model_->a_start[col+1];++p)
    residual[model_->a_index[p]]-=model_->a_value[p];
  for (int i=0;i<m_;++i)
    if (!std::isfinite(residual[i]) || !std::isfinite(magnitude[i]) ||
        std::abs(residual[i])>1e-9*(1+magnitude[i])) { factors_usable_=false; return false; }
  return true;
}


void PinNodeLp::makeTableauUnique() {
  if (tableau_.unique()) return;
  const auto start=std::chrono::steady_clock::now();
  tableau_.reset(new std::vector<double>(*tableau_));
  tableau_copy_bytes_+=bytes();
  tableau_copy_seconds_+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
}

bool PinNodeLp::reuseCertificate(LpSolveResult& result) {
  // Only bounds/statuses changed. The immutable model, basis, point, dual
  // vector and independently checked equality residual are identical.
  double primal=equation_residual_, dual_infeas=0;
  for (int j=0;j<total_;++j) {
    primal=std::max(primal,std::max(lower_[j]-value_[j],value_[j]-upper_[j]));
    const double d=j<n_ ? sense_*verified_col_dual_[j] : dual_[j];
    double violation=0;
    if (position_[j]>=0 || status_[j]==0) violation=std::abs(d);
    else if (lower_[j]!=upper_[j]) violation=std::max(0.0,-d*move(j));
    dual_infeas=std::max(dual_infeas,violation);
  }
  for (int i=0;i<m_;++i)
    primal=std::max(primal,std::max(-upper_[n_+i]-row_value_[i],row_value_[i]+lower_[n_+i]));
  operations_+=2*total_+m_;
  if (primal>primal_tol_ || dual_infeas>dual_tol_) return false;
  // Writable solution accessors expose overlays. Re-publish the canonical
  // independently verified values even when no matrix product was needed.
  std::copy(value_.begin(),value_.begin()+n_,col_value_.begin());
  col_dual_=verified_col_dual_;
  ++certificate_reuses_;
  result.status=LpStatus::kOptimal; result.call_status=LpReturn::kOk;
  result.objective=objective_; result.primal_status=LpSolutionStatus::kFeasible;
  result.dual_status=LpSolutionStatus::kFeasible; result.basis_valid=true;
  result.max_primal_infeasibility=primal;
  result.max_dual_infeasibility=dual_infeas;
  return true;
}

uint64_t PinNodeLp::basisHash() const {
  uint64_t hash=1469598103934665603ULL;
  for (int j=0;j<n_;++j) { hash^=static_cast<unsigned>(colStatus(j))+1; hash*=1099511628211ULL; }
  for (int i=0;i<m_;++i) { hash^=static_cast<unsigned>(rowStatus(i))+1; hash*=1099511628211ULL; }
  return hash;
}

bool PinNodeLp::inverseRow(int row,double* values) const {
  if (!values || !verifyInverseRow(row)) return false;
  std::copy(tableauRow(row)+n_,tableauRow(row)+n_+m_,values); return true;
}
bool PinNodeLp::tableauRow(int row,double* values,const double* inverse) const {
  if (!values || !verifyInverseRow(row)) return false;
  const double* source=inverse ? inverse : tableauRow(row)+n_;
  for(int j=0;j<n_;++j) {
    double sum=0;
    for(int k=model_->a_start[j];k<model_->a_start[j+1];++k)
      sum+=source[model_->a_index[k]]*model_->a_value[k];
    if (!std::isfinite(sum)) return false;
    values[j]=sum;
  }
  return true;
}
bool PinNodeLp::tableauColumn(int col,double* values) const {
  if (!values || !verifyTableauColumn(col)) return false;
  for(int i=0;i<m_;++i) values[i]=tableauEntry(i,col);
  return true;
}
