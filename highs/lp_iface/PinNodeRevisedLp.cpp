#include "lp_iface/PinNodeRevisedLp.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <mutex>

#if defined(HBS_PIN_NODE_REVISED_LAPACK) && defined(__APPLE__)
#if __has_include(<vecLib/thread_api.h>)
#include <vecLib/thread_api.h>
#define HBS_PIN_NODE_ACCELERATE_THREAD_CONTROL 1
#endif
#endif

#if defined(HBS_PIN_NODE_REVISED_LAPACK)
// LP64 BLAS/LAPACK ABI, provided by Apple Accelerate or a compatible
// BLAS/LAPACK library. No dependency is introduced in disabled builds.
extern "C" {
void dgetrf_(const int*, const int*, double*, const int*, int*, int*);
void dgetrs_(const char*, const int*, const int*, const double*, const int*,
             const int*, double*, const int*, int*);
void dgemv_(const char*, const int*, const int*, const double*, const double*,
            const int*, const double*, const int*, const double*, double*,
            const int*);
#if !defined(__APPLE__) && (defined(__GNUC__) || defined(__clang__))
void openblas_set_num_threads(int) __attribute__((weak));
int openblas_get_num_threads(void) __attribute__((weak));
#endif
}
#endif

namespace pin_node_revised {
const int kMaxUpdates = 48;
const int kMaxEpisodePivots = 512;
const int kMaxDegeneratePivots = 64;

// Apple controls are per thread and are restored when the public operation
// returns. OpenBLAS exposes process-wide controls: configure it once, then
// refuse operations if somebody subsequently changed it away from serial.
// An explicitly known serial BLAS may instead define
// HBS_PIN_NODE_REVISED_SERIAL_BLAS. An unknown backend is never assumed serial.
class SerialBlasScope {
 public:
  SerialBlasScope() {
#if defined(HBS_PIN_NODE_REVISED_LAPACK)
#if defined(HBS_PIN_NODE_ACCELERATE_THREAD_CONTROL)
    if (__builtin_available(macOS 15.0, *)) {
      previous_ = BLASGetThreading();
      if (previous_ != BLAS_THREADING_MULTI_THREADED &&
          previous_ != BLAS_THREADING_SINGLE_THREADED) return;
      restore_ = BLASSetThreading(BLAS_THREADING_SINGLE_THREADED) == 0;
      ok_ = restore_ && BLASGetThreading() == BLAS_THREADING_SINGLE_THREADED;
    }
#elif defined(HBS_PIN_NODE_REVISED_SERIAL_BLAS)
    ok_ = true;
#elif !defined(__APPLE__) && (defined(__GNUC__) || defined(__clang__))
    static std::once_flag configure;
    static bool configured = false;
    std::call_once(configure, []() {
      if (openblas_set_num_threads && openblas_get_num_threads) {
        openblas_set_num_threads(1);
        configured = openblas_get_num_threads() == 1;
      }
    });
    ok_ = configured && openblas_get_num_threads &&
          openblas_get_num_threads() == 1;
#endif
#endif
  }
  ~SerialBlasScope() {
#if defined(HBS_PIN_NODE_ACCELERATE_THREAD_CONTROL)
    if (__builtin_available(macOS 15.0, *))
      if (restore_) BLASSetThreading(previous_);
#endif
  }
  bool ok() const { return ok_; }

 private:
  bool ok_ = false;
#if defined(HBS_PIN_NODE_ACCELERATE_THREAD_CONTROL)
  bool restore_ = false;
  BLAS_THREADING previous_ = BLAS_THREADING_MULTI_THREADED;
#endif
};

bool finiteVector(const std::vector<double>& values) {
  for (double value : values)
    if (!std::isfinite(value)) return false;
  return true;
}

bool stopped(std::chrono::steady_clock::time_point start, double seconds,
             const std::atomic<bool>* interrupt) {
  return (interrupt && interrupt->load(std::memory_order_relaxed)) ||
         std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
                 .count() >= seconds;
}

void multiply(bool transpose, int rows, int cols, const double* matrix,
              const double* x, double alpha, double beta, double* y) {
#if defined(HBS_PIN_NODE_REVISED_LAPACK)
  const char trans = transpose ? 'T' : 'N';
  const int increment = 1;
  dgemv_(&trans, &rows, &cols, &alpha, matrix, &rows, x, &increment, &beta,
          y, &increment);
#else
  (void)transpose; (void)rows; (void)cols; (void)matrix;
  (void)x; (void)alpha; (void)beta; (void)y;
#endif
}
}  // namespace pin_node_revised

bool PinNodeRevisedLp::available() {
  const pin_node_revised::SerialBlasScope serial;
  return serial.ok();
}

bool PinNodeRevisedLp::initialize(
    const LpModel& model, const LpBasis& basis, const LpIndex* header,
    const std::vector<double>& col_value, const std::vector<double>& row_value,
    const std::vector<double>& col_dual, const std::vector<double>& row_dual,
    double primal_tol, double dual_tol, double seconds,
    const std::atomic<bool>* interrupt) {
  const auto start = std::chrono::steady_clock::now();
  const pin_node_revised::SerialBlasScope serial;
  factors_usable_ = false;
  n_ = model.num_col; m_ = model.num_row; total_ = n_ + m_;
  if (!serial.ok() || n_ <= 0 || m_ <= 0 || m_ > 4000 || total_ > 24000 ||
      size_t(m_) * n_ > 16 * 1024 * 1024 || !model.consistent() ||
      !basis.valid || !header ||
      basis.col_status.size() != size_t(n_) ||
      basis.row_status.size() != size_t(m_) ||
      col_value.size() != size_t(n_) || row_value.size() != size_t(m_) ||
      col_dual.size() != size_t(n_) || row_dual.size() != size_t(m_) ||
      !(primal_tol > 0) || !(dual_tol > 0) ||
      pin_node_revised::stopped(start, seconds, interrupt)) return false;
  auto original = std::make_shared<OriginalData>();
  original->model = model; original_ = original;
  sense_ = model.sense == LpSense::kMinimize ? 1.0 : -1.0;
  primal_tol_ = primal_tol; dual_tol_ = dual_tol;
  operations_ = 0; verification_seconds_ = 0; pivots_ = 0;
  priced_row_nonzeros_ = priced_row_positions_ = 0;
  priced_csr_entries_ = priced_dense_entries_ = 0;
  priced_candidate_csr_entries_ = priced_full_entries_ = 0;
  csr_pricing_calls_ = dense_pricing_calls_ = 0;
  btran_product_ = ProductStats(); ftran_product_ = ProductStats();
  factor_lower_nonzeros_ = factor_upper_nonzeros_ = 0;
  factor_lower_positions_ = factor_upper_positions_ = 0;
  factorizations_ = 0; certificate_reuses_ = 0; full_verifications_ = 0; devex_resets_ = 0;
  certificate_valid_ = false;
  basic_.assign(header, header + m_); position_.assign(total_, -1);
  devex_reference_ = basic_; devex_weights_.assign(m_, 1.0);
  status_.resize(total_); value_.resize(total_); dual_.resize(total_);
  lower_.resize(total_); upper_.resize(total_);
  col_value_.resize(n_); row_value_.resize(m_);
  col_dual_.resize(n_); row_dual_.resize(m_); certified_col_dual_.resize(n_);
  row_.resize(total_); column_.resize(m_); rhs_.resize(m_);
  solve_work_.resize(m_); solve_small_.reserve(m_);
  product_index_.resize(m_);
  inverse_cache_.resize(m_); column_cache_.resize(m_);
  eta_positions_.clear(); eta_positions_.reserve(pin_node_revised::kMaxUpdates);
  eta_columns_.clear(); eta_columns_.reserve(size_t(m_) * pin_node_revised::kMaxUpdates);
  original->matrix.assign(size_t(m_) * n_, 0);
  original->pricing_row_start.assign(m_ + 1, 0);
  for (int j = 0; j < n_; ++j) {
    if (pin_node_revised::stopped(start, seconds, interrupt)) return false;
    double* column = &original->matrix[size_t(j) * m_];
    for (int k = model.a_start[j]; k < model.a_start[j + 1]; ++k) {
      const double a = model.a_value[k];
      if (!std::isfinite(a)) return false;
      column[model.a_index[k]] += a;
      if (a != 0) ++original->pricing_row_start[model.a_index[k] + 1];
    }
  }
  // Transpose the original CSC entries into immutable CSR once. Dense A
  // remains unchanged for basis construction, column solves and exports.
  for (int i = 0; i < m_; ++i)
    original->pricing_row_start[i + 1] += original->pricing_row_start[i];
  original->pricing_col.resize(original->pricing_row_start[m_]);
  original->pricing_value.resize(original->pricing_row_start[m_]);
  std::vector<int> next = original->pricing_row_start;
  for (int j = 0; j < n_; ++j) {
    if (pin_node_revised::stopped(start, seconds, interrupt)) return false;
    for (int k = model.a_start[j]; k < model.a_start[j + 1]; ++k) {
      const double a = model.a_value[k];
      if (a == 0) continue;
      const int p = next[model.a_index[k]]++;
      original->pricing_col[p] = j;
      original->pricing_value[p] = a;
    }
  }
  operations_ += double(m_) * n_ + 2.0 * model.a_value.size();
  density_ = double(model.a_value.size()) / (double(m_) * n_);
  for (int i = 0; i < m_; ++i) {
    const int variable = basic_[i];
    if (variable < 0 || variable >= total_ || position_[variable] >= 0)
      return false;
    position_[variable] = i;
  }
  for (int j = 0; j < total_; ++j) {
    value_[j] = j < n_ ? col_value[j] : -row_value[j - n_];
    dual_[j] = sense_ * (j < n_ ? col_dual[j] : -row_dual[j - n_]);
    lower_[j] = j < n_ ? model.col_lower[j] : -model.row_upper[j - n_];
    upper_[j] = j < n_ ? model.col_upper[j] : -model.row_lower[j - n_];
    const LpBasisStatus status = j < n_ ? basis.col_status[j] : basis.row_status[j - n_];
    if (status == LpBasisStatus::kNonbasic) return false;
    status_[j] = status == LpBasisStatus::kBasic ? 2 :
                 status == LpBasisStatus::kLower ? -1 :
                 status == LpBasisStatus::kUpper ? 1 : 0;
    if (j >= n_ && status_[j] != 2) status_[j] = -status_[j];
    if ((position_[j] >= 0) != (status_[j] == 2) ||
        std::isnan(lower_[j]) || std::isnan(upper_[j]) ||
        lower_[j] > upper_[j]) return false;
  }
  if (pin_node_revised::stopped(start, seconds, interrupt) || !factorize() ||
      pin_node_revised::stopped(start, seconds, interrupt)) return false;
  LpSolveResult check;
  if (!verify(check)) return false;
  // Check one solve of the new factors immediately, without constructing
  // their inverse. Every exported row/column is independently checked too.
  if (!verifyInverseRow(0)) return false;
  return !pin_node_revised::stopped(start, seconds, interrupt);
}

void PinNodeRevisedLp::invalidateExports() {
  inverse_cache_row_ = -1; column_cache_col_ = -1;
}

void PinNodeRevisedLp::resetDevexFrame() {
  devex_reference_ = basic_;
  std::fill(devex_weights_.begin(), devex_weights_.end(), 1.0);
  ++devex_resets_;
}

bool PinNodeRevisedLp::factorize() {
  factors_usable_ = false;
  invalidateExports();
  auto anchor = std::make_shared<AnchorData>();
  anchor->logical_position.assign(m_, -1);
  for (int i = 0; i < m_; ++i) {
    if (basic_[i] < n_) anchor->structural_positions.push_back(i);
    else anchor->logical_position[basic_[i] - n_] = i;
  }
  for (int i = 0; i < m_; ++i)
    if (anchor->logical_position[i] < 0) anchor->missing_rows.push_back(i);
  factor_dim_ = int(anchor->structural_positions.size());
  if (anchor->missing_rows.size() != size_t(factor_dim_)) return false;
  anchor->factor.resize(size_t(factor_dim_) * factor_dim_);
  anchor->factor_pivots.resize(factor_dim_);
  anchor->structural_basis.resize(size_t(m_) * factor_dim_);
  solve_small_.resize(factor_dim_);
  for (int j = 0; j < factor_dim_; ++j) {
    const int variable = basic_[anchor->structural_positions[j]];
    const double* source = &original_->matrix[size_t(variable) * m_];
    std::copy(source, source + m_, &anchor->structural_basis[size_t(j) * m_]);
    for (int i = 0; i < factor_dim_; ++i)
      anchor->factor[size_t(j) * factor_dim_ + i] = source[anchor->missing_rows[i]];
  }
  if (factor_dim_) {
#if defined(HBS_PIN_NODE_REVISED_LAPACK)
    int info = 0;
    dgetrf_(&factor_dim_, &factor_dim_, anchor->factor.data(), &factor_dim_,
             anchor->factor_pivots.data(), &info);
    operations_ += (2.0 / 3.0) * factor_dim_ * factor_dim_ * factor_dim_;
    if (info != 0 || !pin_node_revised::finiteVector(anchor->factor)) return false;
#else
    return false;
#endif
  }
  // Observe exact fill in the existing LU once per successful anchor. This
  // does not discard small factors or change LAPACK's solve path.
  for (int j = 0; j < factor_dim_; ++j)
    for (int i = 0; i < factor_dim_; ++i) {
      if (anchor->factor[size_t(j) * factor_dim_ + i] == 0) continue;
      if (i > j) ++factor_lower_nonzeros_;
      else ++factor_upper_nonzeros_;
    }
  factor_lower_positions_ += LpCount(factor_dim_) * (factor_dim_ - 1) / 2;
  factor_upper_positions_ += LpCount(factor_dim_) * (factor_dim_ + 1) / 2;
  eta_positions_.clear(); eta_columns_.clear();
  anchor_ = anchor;
  ++factorizations_; factors_usable_ = true;
  return true;
}

void PinNodeRevisedLp::subtractAnchorProduct(bool transpose, const double* x,
                                             double* y) const {
  const int input_size = transpose ? m_ : factor_dim_;
  const int output_size = transpose ? factor_dim_ : m_;
  int nonzeros = 0;
  for (int i = 0; i < input_size; ++i)
    if (x[i] != 0) product_index_[nonzeros++] = i;
  ProductStats& stats = transpose ? btran_product_ : ftran_product_;
  const LpCount candidate = LpCount(nonzeros) * output_size;
  const LpCount full = LpCount(m_) * factor_dim_;
  stats.input_nonzeros += nonzeros; stats.input_positions += input_size;
  stats.candidate_entries += candidate; stats.full_entries += full;
  LpCount entries = full;
  // Gathered rows / indexed AXPYs cost more per slot than GEMV. As with
  // pricing, this 1/4 crossover is deliberately conservative, not calibrated.
  if (candidate <= full / 4) {
    if (transpose) {
      for (int j = 0; j < factor_dim_; ++j) {
        const double* column = &anchor_->structural_basis[size_t(j) * m_];
        double sum = 0;
        for (int p = 0; p < nonzeros; ++p) {
          const int i = product_index_[p];
          sum += column[i] * x[i];
        }
        y[j] -= sum;
      }
    } else {
      for (int p = 0; p < nonzeros; ++p) {
        const int j = product_index_[p];
        const double* column = &anchor_->structural_basis[size_t(j) * m_];
        const double value = x[j];
        for (int i = 0; i < m_; ++i) y[i] -= column[i] * value;
      }
    }
    entries = candidate;
    ++stats.sparse_calls;
  } else {
    pin_node_revised::multiply(transpose, m_, factor_dim_,
        anchor_->structural_basis.data(), x, -1, 1, y);
    ++stats.dense_calls;
  }
  stats.processed_entries += entries;
  operations_ += 2.0 * entries;
}

bool PinNodeRevisedLp::anchorSolve(bool transpose, std::vector<double>& rhs) const {
  if (!factors_usable_ || rhs.size() != size_t(m_)) return false;
  if (transpose) {
    std::fill(solve_work_.begin(), solve_work_.end(), 0);
    for (int i = 0; i < m_; ++i)
      if (anchor_->logical_position[i] >= 0) solve_work_[i] = rhs[anchor_->logical_position[i]];
    for (int j = 0; j < factor_dim_; ++j)
      solve_small_[j] = rhs[anchor_->structural_positions[j]];
    if (factor_dim_)
      subtractAnchorProduct(true, solve_work_.data(), solve_small_.data());
  } else {
    for (int j = 0; j < factor_dim_; ++j)
      solve_small_[j] = rhs[anchor_->missing_rows[j]];
  }
  if (factor_dim_) {
#if defined(HBS_PIN_NODE_REVISED_LAPACK)
    const char trans = transpose ? 'T' : 'N';
    const int nrhs = 1;
    int info = 0;
    dgetrs_(&trans, &factor_dim_, &nrhs, anchor_->factor.data(), &factor_dim_,
             anchor_->factor_pivots.data(), solve_small_.data(), &factor_dim_, &info);
    if (info != 0) return false;
#else
    return false;
#endif
  }
  if (transpose) {
    for (int j = 0; j < factor_dim_; ++j)
      solve_work_[anchor_->missing_rows[j]] = solve_small_[j];
    rhs.swap(solve_work_);
  } else {
    std::copy(rhs.begin(), rhs.end(), solve_work_.begin());
    if (factor_dim_)
      subtractAnchorProduct(false, solve_small_.data(), solve_work_.data());
    for (int j = 0; j < factor_dim_; ++j)
      rhs[anchor_->structural_positions[j]] = solve_small_[j];
    for (int i = 0; i < m_; ++i)
      if (anchor_->logical_position[i] >= 0) rhs[anchor_->logical_position[i]] = solve_work_[i];
  }
  operations_ += 2.0 * factor_dim_ * factor_dim_;
  return pin_node_revised::finiteVector(rhs);
}

bool PinNodeRevisedLp::solveBasis(bool transpose, std::vector<double>& rhs) const {
  if (!factors_usable_) return false;
  if (transpose) {
    for (int e = int(eta_positions_.size()) - 1; e >= 0; --e) {
      const int r = eta_positions_[e];
      const double* u = &eta_columns_[size_t(e) * m_];
      double value = rhs[r];
      for (int i = 0; i < m_; ++i)
        if (i != r) value -= u[i] * rhs[i];
      rhs[r] = value / u[r];
    }
    if (!anchorSolve(true, rhs)) return false;
  } else {
    if (!anchorSolve(false, rhs)) return false;
    for (int e = 0; e < int(eta_positions_.size()); ++e) {
      const int r = eta_positions_[e];
      const double* u = &eta_columns_[size_t(e) * m_];
      const double value = rhs[r] / u[r];
      for (int i = 0; i < m_; ++i)
        if (i != r) rhs[i] -= u[i] * value;
      rhs[r] = value;
    }
  }
  operations_ += 2.0 * m_ * eta_positions_.size();
  return pin_node_revised::finiteVector(rhs);
}

bool PinNodeRevisedLp::price(const std::vector<double>& inverse_row,
                             std::vector<double>& row) const {
  LpCount csr_entries = 0, row_nonzeros = 0;
  for (int i = 0; i < m_; ++i) {
    if (inverse_row[i] == 0) continue;
    ++row_nonzeros;
    csr_entries += original_->pricing_row_start[i + 1] -
                   original_->pricing_row_start[i];
  }
  const LpCount full_entries = LpCount(m_) * n_;
  LpCount entries = 0;
  // Indexed CSR updates have more traffic per coefficient than dense GEMV.
  // This conservative 1/4 work crossover is experimental, not calibrated.
  if (csr_entries <= full_entries / 4) {
    std::fill(row.begin(), row.begin() + n_, 0.0);
    for (int i = 0; i < m_; ++i) {
      const double x = inverse_row[i];
      if (x == 0) continue;
      for (int p = original_->pricing_row_start[i];
           p < original_->pricing_row_start[i + 1]; ++p)
        row[original_->pricing_col[p]] += x * original_->pricing_value[p];
    }
    entries = csr_entries;
    priced_csr_entries_ += entries;
    ++csr_pricing_calls_;
  } else {
    pin_node_revised::multiply(true, m_, n_, original_->matrix.data(),
                              inverse_row.data(), 1, 0, row.data());
    entries = full_entries;
    priced_dense_entries_ += entries;
    ++dense_pricing_calls_;
  }
  priced_row_nonzeros_ += row_nonzeros;
  priced_row_positions_ += m_;
  priced_candidate_csr_entries_ += csr_entries;
  priced_full_entries_ += full_entries;
  std::copy(inverse_row.begin(), inverse_row.end(), row.begin() + n_);
  operations_ += 2.0 * entries + m_;
  return pin_node_revised::finiteVector(row);
}

bool PinNodeRevisedLp::priceForTesting(const std::vector<double>& inverse_row,
                                      std::vector<double>& row) const {
  const pin_node_revised::SerialBlasScope serial;
  if (!serial.ok() || !factors_usable_ || inverse_row.size()!=size_t(m_) ||
      !pin_node_revised::finiteVector(inverse_row)) return false;
  row.resize(total_);
  return price(inverse_row,row);
}

int PinNodeRevisedLp::move(int variable) const {
  if (lower_[variable] == upper_[variable]) return 0;
  return status_[variable] == -1 ? 1 : status_[variable] == 1 ? -1 : 0;
}

bool PinNodeRevisedLp::repair(
    const double* col_lower, const double* col_upper, const double* row_lower,
    const double* row_upper, const LpSolveRequest& request, LpSolveResult& result) {
  const auto start = std::chrono::steady_clock::now();
  const pin_node_revised::SerialBlasScope serial;
  const LpCount pivot_start = pivots_;
  if (!serial.ok() || !factors_usable_ || !col_lower || !col_upper || !row_lower || !row_upper ||
      request.start != LpStart::kWarm ||
      (request.method != LpMethod::kDefault && request.method != LpMethod::kDualSimplex) ||
      request.work_limit < kLpInf || request.work_deadline < kLpInf ||
      request.iteration_limit < 0 ||
      pin_node_revised::stopped(start, request.time_limit, request.interrupt))
    return false;
  const LpCount episode_limit = std::min<LpCount>(
      request.iteration_limit, pin_node_revised::kMaxEpisodePivots);
  std::fill(rhs_.begin(), rhs_.end(), 0);
  bool endpoint_changed = false;
  for (int j = 0; j < total_; ++j) {
    lower_[j] = j < n_ ? col_lower[j] : -row_upper[j - n_];
    upper_[j] = j < n_ ? col_upper[j] : -row_lower[j - n_];
    if (std::isnan(lower_[j]) || std::isnan(upper_[j]) ||
        lower_[j] > upper_[j]) return false;
    if (position_[j] >= 0) continue;
    double next = value_[j];
    if (lower_[j] == upper_[j]) { next = lower_[j]; status_[j] = -1; }
    else if (dual_[j] > dual_tol_) {
      if (!finiteLower(lower_[j])) return false;
      next = lower_[j]; status_[j] = -1;
    } else if (dual_[j] < -dual_tol_) {
      if (!finiteUpper(upper_[j])) return false;
      next = upper_[j]; status_[j] = 1;
    } else if (status_[j] == -1 && finiteLower(lower_[j])) next = lower_[j];
    else if (status_[j] == 1 && finiteUpper(upper_[j])) next = upper_[j];
    else if (finiteLower(lower_[j])) { next = lower_[j]; status_[j] = -1; }
    else if (finiteUpper(upper_[j])) { next = upper_[j]; status_[j] = 1; }
    else { next = 0; status_[j] = 0; }
    const double delta = next - value_[j];
    if (!std::isfinite(next) || !std::isfinite(delta)) return false;
    if (delta != 0) {
      certificate_valid_ = false;
      endpoint_changed = true;
      if (j < n_) {
        for (int p = original_->model.a_start[j]; p < original_->model.a_start[j + 1]; ++p)
          rhs_[original_->model.a_index[p]] += original_->model.a_value[p] * delta;
        operations_ += 2.0 * (original_->model.a_start[j + 1] - original_->model.a_start[j]);
      } else rhs_[j - n_] += delta;
      value_[j] = next;
    }
  }
  if (endpoint_changed) {
    if (!solveBasis(false, rhs_)) return false;
    for (int i = 0; i < m_; ++i) value_[basic_[i]] -= rhs_[i];
  }
  int degenerate = 0;
  while (true) {
    if (pin_node_revised::stopped(start, request.time_limit, request.interrupt))
      return false;
    int r = -1;
    double best_score = 0, target = 0, sign = 0;
    for (int i = 0; i < m_; ++i) {
      const int variable = basic_[i];
      const double below = lower_[variable] - value_[variable];
      const double above = value_[variable] - upper_[variable];
      const bool lower_side = below >= above;
      const double infeasibility = lower_side ? below : above;
      if (infeasibility <= primal_tol_) continue;
      const double weight = devex_weights_[i];
      if (!std::isfinite(weight) || weight < 1.0) return false;
      const double score = infeasibility * infeasibility / weight;
      if (score > best_score) {
        best_score = score; r = i;
        target = lower_side ? lower_[variable] : upper_[variable];
        sign = lower_side ? 1.0 : -1.0;
      }
    }
    operations_ += m_;
    if (r < 0) break;
    if (pivots_ - pivot_start >= episode_limit ||
        degenerate > pin_node_revised::kMaxDegeneratePivots) return false;
    std::fill(rhs_.begin(), rhs_.end(), 0); rhs_[r] = 1;
    if (!solveBasis(true, rhs_) || !price(rhs_, row_)) return false;
    // Current basic columns are identity up to solve roundoff. Their exact
    // values avoid accumulating numerical reduced costs on basic variables.
    for (int i = 0; i < m_; ++i) row_[basic_[i]] = i == r ? 1.0 : 0.0;

    // h_F is row r of B^-1 B_F. Compute its exact frame norm from
    // the row already priced; no extra solve or inverse is needed.
    double frame_norm = 0;
    for (int variable : devex_reference_)
      frame_norm += row_[variable] * row_[variable];
    frame_norm = std::max(1.0, frame_norm);
    const double old_weight = devex_weights_[r];
    // The ratio concerns squared weights. Resetting before this pivot
    // makes h_F=e_r exactly, so the same priced row remains usable.
    if (!std::isfinite(frame_norm) || frame_norm / old_weight > 9.0 ||
        old_weight / frame_norm > 9.0) {
      resetDevexFrame(); frame_norm = 1.0;
    }
    operations_ += 2.0 * m_;

    // Harris two-pass dual ratio test: first permit the feasibility
    // tolerance, then choose a strong pivot within that relaxed step.
    double relaxed_step = kLpInf;
    for (int j = 0; j < total_; ++j) {
      if (position_[j] >= 0 || lower_[j] == upper_[j]) continue;
      const double a = -sign * row_[j];
      const int direction = status_[j] == 0 ? (a > 0 ? 1 : -1) : move(j);
      const double alpha = a * direction;
      if (alpha > 1e-10)
        relaxed_step = std::min(relaxed_step,
            (std::max(0.0, dual_[j] * direction) + dual_tol_) / alpha);
    }
    int q = -1; double largest_pivot = 0, step = 0;
    for (int j = 0; j < total_; ++j) {
      if (position_[j] >= 0 || lower_[j] == upper_[j]) continue;
      const double a = -sign * row_[j];
      const int direction = status_[j] == 0 ? (a > 0 ? 1 : -1) : move(j);
      const double alpha = a * direction;
      if (alpha <= 1e-10) continue;
      const double candidate = std::max(0.0, dual_[j] * direction) / alpha;
      if (candidate <= relaxed_step && std::abs(a) > largest_pivot) {
        q = j; largest_pivot = std::abs(a); step = candidate;
      }
    }
    operations_ += 2.0 * total_;
    if (q < 0 || !std::isfinite(relaxed_step)) return false;
    if (q < n_)
      std::copy(&original_->matrix[size_t(q) * m_], &original_->matrix[size_t(q + 1) * m_], column_.begin());
    else { std::fill(column_.begin(), column_.end(), 0); column_[q - n_] = 1; }
    if (!solveBasis(false, column_)) return false;
    const double pivot = column_[r];
    if (!std::isfinite(pivot) || std::abs(pivot) <= 1e-10 ||
        std::abs(pivot - row_[q]) > 1e-8 * (1 + std::abs(pivot))) return false;
    const int p = basic_[r];
    const double change = (value_[p] - target) / pivot;
    const double next = value_[q] + change;
    const double theta = dual_[q] / row_[q];
    if (!std::isfinite(change) || !std::isfinite(next) || !std::isfinite(theta))
      return false;
    certificate_valid_ = false;
    for (int i = 0; i < m_; ++i) value_[basic_[i]] -= column_[i] * change;
    value_[p] = target; value_[q] = next;
    for (int j = 0; j < total_; ++j) dual_[j] -= theta * row_[j];
    dual_[q] = 0;
    eta_positions_.push_back(r);
    eta_columns_.insert(eta_columns_.end(), column_.begin(), column_.end());
    basic_[r] = q; position_[q] = r; position_[p] = -1;
    status_[q] = 2; status_[p] = sign > 0 ? -1 : 1;
    ++pivots_; invalidateExports();
    const double new_weight = std::max(1.0, frame_norm / pivot / pivot);
    bool weights_finite = std::isfinite(new_weight);
    for (int i = 0; i < m_ && weights_finite; ++i) {
      if (i == r) continue;
      const double candidate = column_[i] * column_[i] * new_weight;
      weights_finite = std::isfinite(candidate);
      if (weights_finite)
        devex_weights_[i] = std::max(devex_weights_[i], candidate);
    }
    if (weights_finite) devex_weights_[r] = new_weight;
    else resetDevexFrame();  // Pricing arithmetic must not spoil valid factors.
    operations_ += 2.0 * (m_ + total_) + 3.0 * m_;
    degenerate = step <= 1e-12 ? degenerate + 1 : 0;
    double maximum = 0;
    for (double x : column_) maximum = std::max(maximum, std::abs(x));
    if (eta_positions_.size() >= size_t(pin_node_revised::kMaxUpdates) ||
        std::abs(pivot) < 1e-7 * maximum) {
      if (!factorize() || !recompute()) return false;
    }
  }
  if (!(certificate_valid_ && verifyCached(result)) && !verify(result)) {
    // A fresh own factorization and one reconstruction can recover drift;
    // it is still independent of the native simplex implementation.
    if (!factorize() || !recompute() || !verify(result)) return false;
  }
  if (pin_node_revised::stopped(start, request.time_limit, request.interrupt))
    return false;
  result.simplex_iterations = pivots_ - pivot_start;
  result.ipm_iterations = 0; result.crossover_iterations = 0;
  return true;
}

bool PinNodeRevisedLp::recompute() {
  certificate_valid_ = false;
  std::fill(rhs_.begin(), rhs_.end(), 0);
  for (int j = 0; j < total_; ++j) {
    if (position_[j] >= 0 || value_[j] == 0) continue;
    if (j < n_)
      for (int p = original_->model.a_start[j]; p < original_->model.a_start[j + 1]; ++p)
        rhs_[original_->model.a_index[p]] -= original_->model.a_value[p] * value_[j];
    else rhs_[j - n_] -= value_[j];
  }
  if (!solveBasis(false, rhs_)) return false;
  for (int i = 0; i < m_; ++i) value_[basic_[i]] = rhs_[i];
  for (int i = 0; i < m_; ++i)
    rhs_[i] = basic_[i] < n_ ? sense_ * original_->model.col_cost[basic_[i]] : 0;
  if (!solveBasis(true, rhs_) || !price(rhs_, row_)) return false;
  for (int j = 0; j < total_; ++j)
    dual_[j] = (j < n_ ? sense_ * original_->model.col_cost[j] : 0) - row_[j];
  for (int i = 0; i < m_; ++i) dual_[basic_[i]] = 0;
  operations_ += 2.0 * original_->model.a_value.size() + total_;
  return pin_node_revised::finiteVector(value_) && pin_node_revised::finiteVector(dual_);
}

bool PinNodeRevisedLp::verify(LpSolveResult& result) {
  const auto start = std::chrono::steady_clock::now();
  ++full_verifications_;
  certificate_valid_ = false;
  std::fill(row_value_.begin(), row_value_.end(), 0);
  for (int i = 0; i < m_; ++i) row_dual_[i] = -sense_ * dual_[n_ + i];
  double primal = 0, dual_infeasibility = 0, objective = original_->model.offset;
  bool valid = true;
  for (int j = 0; j < n_; ++j) {
    double rc = original_->model.col_cost[j];
    col_value_[j] = value_[j]; objective += original_->model.col_cost[j] * value_[j];
    for (int p = original_->model.a_start[j]; p < original_->model.a_start[j + 1]; ++p) {
      const int row = original_->model.a_index[p]; const double a = original_->model.a_value[p];
      row_value_[row] += a * value_[j]; rc -= a * row_dual_[row];
    }
    col_dual_[j] = rc;
    valid &= std::isfinite(rc) &&
             std::abs(sense_ * rc - dual_[j]) <=
                 dual_tol_ * (1 + std::abs(rc) + std::abs(dual_[j]));
  }
  for (int j = 0; j < total_; ++j) {
    valid &= std::isfinite(value_[j]) && std::isfinite(dual_[j]);
    primal = std::max(primal, std::max(lower_[j] - value_[j], value_[j] - upper_[j]));
    const double d = j < n_ ? sense_ * col_dual_[j] : dual_[j];
    double infeasibility = 0;
    if (position_[j] >= 0 || status_[j] == 0) infeasibility = std::abs(d);
    else if (lower_[j] != upper_[j]) infeasibility = std::max(0.0, -d * move(j));
    dual_infeasibility = std::max(dual_infeasibility, infeasibility);
    // A nonbasic variable must be at its declared endpoint. This also
    // checks complementary slackness independently of incremental updates.
    if (position_[j] < 0) {
      if (status_[j] == -1) primal = std::max(primal, std::abs(value_[j] - lower_[j]));
      else if (status_[j] == 1) primal = std::max(primal, std::abs(value_[j] - upper_[j]));
      else primal = std::max(primal, std::abs(value_[j]));
    }
  }
  for (int i = 0; i < m_; ++i) {
    valid &= std::isfinite(row_value_[i]);
    primal = std::max(primal, std::abs(row_value_[i] + value_[n_ + i]));
    primal = std::max(primal, std::max(-upper_[n_ + i] - row_value_[i],
                                      row_value_[i] + lower_[n_ + i]));
  }
  operations_ += 4.0 * original_->model.a_value.size() + 2.0 * total_;
  verification_seconds_ += std::chrono::duration<double>(
      std::chrono::steady_clock::now() - start).count();
  if (!valid || primal > primal_tol_ || dual_infeasibility > dual_tol_ ||
      !std::isfinite(objective)) return false;
  objective_ = objective;
  result.status = LpStatus::kOptimal; result.call_status = LpReturn::kOk;
  result.objective = objective;
  result.primal_status = LpSolutionStatus::kFeasible;
  result.dual_status = LpSolutionStatus::kFeasible; result.basis_valid = true;
  result.max_primal_infeasibility = primal;
  result.max_dual_infeasibility = dual_infeasibility;
  certified_col_dual_ = col_dual_;
  certificate_ = result; certificate_valid_ = true;
  return true;
}

bool PinNodeRevisedLp::verifyCached(LpSolveResult& result) {
  if (!certificate_valid_) return false;
  double primal = certificate_.max_primal_infeasibility;
  double dual_infeasibility = 0;
  for (int j = 0; j < total_; ++j) {
    if (!std::isfinite(value_[j])) return false;
    primal = std::max(primal, std::max(lower_[j] - value_[j], value_[j] - upper_[j]));
    const double d = j < n_ ? sense_ * certified_col_dual_[j] : dual_[j];
    double infeasibility = 0;
    if (position_[j] >= 0 || status_[j] == 0) infeasibility = std::abs(d);
    else if (lower_[j] != upper_[j]) infeasibility = std::max(0.0, -d * move(j));
    dual_infeasibility = std::max(dual_infeasibility, infeasibility);
    if (position_[j] < 0) {
      if (status_[j] == -1) primal = std::max(primal, std::abs(value_[j] - lower_[j]));
      else if (status_[j] == 1) primal = std::max(primal, std::abs(value_[j] - upper_[j]));
      else primal = std::max(primal, std::abs(value_[j]));
    }
  }
  for (int i = 0; i < m_; ++i)
    primal = std::max(primal, std::max(-upper_[n_ + i] - row_value_[i],
                                      row_value_[i] + lower_[n_ + i]));
  operations_ += 2.0 * total_ + m_;
  if (primal > primal_tol_ || dual_infeasibility > dual_tol_) return false;
  std::copy(value_.begin(), value_.begin() + n_, col_value_.begin());
  col_dual_ = certified_col_dual_;
  result = certificate_;
  result.max_primal_infeasibility = primal;
  result.max_dual_infeasibility = dual_infeasibility;
  certificate_ = result; ++certificate_reuses_;
  return true;
}

LpBasisStatus PinNodeRevisedLp::colStatus(int col) const {
  return status_[col] == 2 ? LpBasisStatus::kBasic : status_[col] < 0 ?
         LpBasisStatus::kLower : status_[col] > 0 ? LpBasisStatus::kUpper : LpBasisStatus::kZero;
}
LpBasisStatus PinNodeRevisedLp::rowStatus(int row) const {
  const int status = status_[n_ + row];
  return status == 2 ? LpBasisStatus::kBasic : status < 0 ?
         LpBasisStatus::kUpper : status > 0 ? LpBasisStatus::kLower : LpBasisStatus::kZero;
}
void PinNodeRevisedLp::getBasis(LpBasis& basis) const {
  basis.clear(); basis.valid = true; basis.exact = true;
  basis.col_status.resize(n_); basis.row_status.resize(m_);
  for (int j = 0; j < n_; ++j) basis.col_status[j] = colStatus(j);
  for (int i = 0; i < m_; ++i) basis.row_status[i] = rowStatus(i);
}
bool PinNodeRevisedLp::sameBasis(const LpBasis& basis) const {
  if (!basis.valid || basis.col_status.size() != size_t(n_) ||
      basis.row_status.size() != size_t(m_)) return false;
  for (int j = 0; j < n_; ++j) if (basis.col_status[j] != colStatus(j)) return false;
  for (int i = 0; i < m_; ++i) if (basis.row_status[i] != rowStatus(i)) return false;
  return true;
}

bool PinNodeRevisedLp::checkInverseRow(int row, const std::vector<double>& inverse) const {
  if (!pin_node_revised::finiteVector(inverse)) return false;
  for (int k = 0; k < m_; ++k) {
    const int variable = basic_[k]; double sum = 0, magnitude = 0;
    if (variable >= n_) { sum = inverse[variable - n_]; magnitude = std::abs(sum); }
    else for (int p = original_->model.a_start[variable]; p < original_->model.a_start[variable + 1]; ++p) {
      const double term = inverse[original_->model.a_index[p]] * original_->model.a_value[p];
      sum += term; magnitude += std::abs(term);
    }
    if (!std::isfinite(sum) || !std::isfinite(magnitude) ||
        std::abs(sum - (k == row)) > 1e-9 * (1 + magnitude)) return false;
  }
  operations_ += 2.0 * original_->model.a_value.size();
  return true;
}
bool PinNodeRevisedLp::verifyInverseRow(int row) const {
  const pin_node_revised::SerialBlasScope serial;
  if (!serial.ok() || !factors_usable_ || row < 0 || row >= m_) return false;
  if (inverse_cache_row_ == row) return true;
  std::fill(inverse_cache_.begin(), inverse_cache_.end(), 0);
  inverse_cache_[row] = 1;
  if (!solveBasis(true, inverse_cache_) || !checkInverseRow(row, inverse_cache_)) {
    factors_usable_ = false; return false;
  }
  inverse_cache_row_ = row;
  return true;
}
bool PinNodeRevisedLp::inverseRow(int row, double* values) const {
  if (!values || !verifyInverseRow(row)) return false;
  std::copy(inverse_cache_.begin(), inverse_cache_.end(), values);
  return true;
}
bool PinNodeRevisedLp::tableauRow(int row, double* values,
                                 const double* inverse_row) const {
  const pin_node_revised::SerialBlasScope serial;
  if (!serial.ok()) return false;
  if (!values || !verifyInverseRow(row)) return false;
  const double* inverse = inverse_row ? inverse_row : inverse_cache_.data();
  pin_node_revised::multiply(true, m_, n_, original_->matrix.data(), inverse, 1, 0, values);
  operations_ += 2.0 * m_ * n_;
  for (int j = 0; j < n_; ++j) if (!std::isfinite(values[j])) return false;
  return true;
}
bool PinNodeRevisedLp::checkColumn(int col, const std::vector<double>& values) const {
  if (!pin_node_revised::finiteVector(values)) return false;
  std::vector<double> residual(m_, 0), magnitude(m_, 0);
  for (int k = 0; k < m_; ++k) {
    const int variable = basic_[k]; const double w = values[k];
    if (variable >= n_) { residual[variable - n_] += w; magnitude[variable - n_] += std::abs(w); }
    else for (int p = original_->model.a_start[variable]; p < original_->model.a_start[variable + 1]; ++p) {
      const int row = original_->model.a_index[p]; const double term = original_->model.a_value[p] * w;
      residual[row] += term; magnitude[row] += std::abs(term);
    }
  }
  for (int p = original_->model.a_start[col]; p < original_->model.a_start[col + 1]; ++p)
    residual[original_->model.a_index[p]] -= original_->model.a_value[p];
  for (int i = 0; i < m_; ++i)
    if (!std::isfinite(residual[i]) || !std::isfinite(magnitude[i]) ||
        std::abs(residual[i]) > 1e-9 * (1 + magnitude[i])) return false;
  operations_ += 2.0 * original_->model.a_value.size();
  return true;
}
bool PinNodeRevisedLp::verifyTableauColumn(int col) const {
  const pin_node_revised::SerialBlasScope serial;
  if (!serial.ok() || !factors_usable_ || col < 0 || col >= n_) return false;
  if (column_cache_col_ == col) return true;
  std::copy(&original_->matrix[size_t(col) * m_], &original_->matrix[size_t(col + 1) * m_], column_cache_.begin());
  if (!solveBasis(false, column_cache_) || !checkColumn(col, column_cache_)) {
    factors_usable_ = false; return false;
  }
  column_cache_col_ = col;
  return true;
}
bool PinNodeRevisedLp::tableauColumn(int col, double* values) const {
  if (!values || !verifyTableauColumn(col)) return false;
  std::copy(column_cache_.begin(), column_cache_.end(), values);
  return true;
}
size_t PinNodeRevisedLp::bytes() const {
  if (!original_ || !anchor_) return 0;
  return sizeof(double) * (original_->matrix.size() + original_->pricing_value.size() +
                          anchor_->structural_basis.size() + anchor_->factor.size() +
                          eta_columns_.size() + value_.size() + dual_.size() +
                          lower_.size() + upper_.size() + row_.size() + column_.size() +
                          rhs_.size() + solve_work_.size() + solve_small_.size() +
                          devex_weights_.size()) + sizeof(int) *
      (devex_reference_.size() + original_->pricing_row_start.size() +
       original_->pricing_col.size() + product_index_.size());
}
