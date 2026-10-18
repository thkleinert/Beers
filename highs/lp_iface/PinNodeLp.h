// Independent warm-node bounded-variable dual simplex prototype.
// Available under the MIT License; see LICENSE.
#ifndef LP_IFACE_PIN_NODE_LP_H_
#define LP_IFACE_PIN_NODE_LP_H_

#include "lp_iface/LpSolverTypes.h"
#include <memory>

// A packed tableau is retained across bound changes. Logical columns are +I
// in A*x+z=0, hence -row_upper <= z <= -row_lower. Cold initialization is
// deliberately supplied by the owner, not implemented by this kernel.
class PinNodeLp {
 public:
  enum Decline { kNone, kLimit, kBounds, kDual, kRatio, kNumerical, kDegenerate, kPivotLimit, kVerification, kFactors, kNumDeclines };
  bool initialize(const LpModel& model, const LpBasis& basis,
                  const LpIndex* header, const std::vector<double>& inverse,
                  const std::vector<double>& col_value,
                  const std::vector<double>& row_value,
                  const std::vector<double>& col_dual,
                  const std::vector<double>& row_dual, double primal_tol,
                  double dual_tol, double seconds = kLpInf,
                  const std::atomic<bool>* interrupt = nullptr);
  // Only a validated optimal result is accepted. A false return may have
  // changed scratch state: the owner must discard it and solve the model.
  bool repair(const double* col_lower, const double* col_upper,
              const double* row_lower, const double* row_upper,
              const LpSolveRequest& request, LpSolveResult& result);
  void getBasis(LpBasis& basis) const;
  bool sameBasis(const LpBasis& basis) const;
  uint64_t basisHash() const;
  bool inverseRow(int row,double* values) const;
  bool tableauRow(int row,double* values,const double* inverse=nullptr) const;
  bool tableauColumn(int col,double* values) const;
  bool verifyInverseRow(int row) const;
  bool verifyTableauColumn(int col) const;
  bool factorsUsable() const { return factors_usable_; }
  std::vector<double>& mutableColValues() { return col_value_; }
  std::vector<double>& mutableColDuals() { return col_dual_; }
  const LpIndex* header() const { return basic_.data(); }
  LpIndex numCols() const { return n_; }
  LpIndex numRows() const { return m_; }
  const double* tableauRow(LpIndex i) const { return tableau_->data()+size_t(i)*total_; }
  double tableauEntry(LpIndex i, LpIndex j) const {
    return (*tableau_)[size_t(i)*total_+j];
  }
  LpBasisStatus colStatus(LpIndex j) const;
  LpBasisStatus rowStatus(LpIndex i) const;
  const std::vector<double>& colValues() const { return col_value_; }
  const std::vector<double>& rowValues() const { return row_value_; }
  const std::vector<double>& colDuals() const { return col_dual_; }
  const std::vector<double>& rowDuals() const { return row_dual_; }
  const std::vector<double>& edgeWeights() const;
  double objective() const { return objective_; }
  double density() const { return density_; }
  size_t bytes() const { return tableau_ ? tableau_->size()*sizeof(double) : 0; }
  double operations() const { return operations_; }
  double verificationSeconds() const { return verification_seconds_; }
  LpCount pivots() const { return pivots_; }
  LpCount certificateReuses() const { return certificate_reuses_; }
  LpCount fullVerifications() const { return full_verifications_; }
  Decline lastDecline() const { return last_decline_; }
  size_t tableauCopyBytes() const { return tableau_copy_bytes_; }
  double tableauCopySeconds() const { return tableau_copy_seconds_; }

 private:
  bool verify(LpSolveResult& result);
  bool reuseCertificate(LpSolveResult& result);
  bool fail(Decline reason) { last_decline_=reason; return false; }
  void makeTableauUnique();
  bool finiteLower(double x) const { return x > -kLpInfiniteBound; }
  bool finiteUpper(double x) const { return x < kLpInfiniteBound; }
  int move(LpIndex j) const;
  std::shared_ptr<const LpModel> model_;
  std::shared_ptr<std::vector<double>> tableau_;
  int n_ = 0, m_ = 0, total_ = 0;
  double sense_ = 1, primal_tol_ = 1e-7, dual_tol_ = 1e-7;
  double objective_ = 0, density_ = 0, operations_ = 0;
  double verification_seconds_ = 0;
  LpCount pivots_ = 0, certificate_reuses_ = 0, full_verifications_ = 0;
  Decline last_decline_ = kNone;
  size_t tableau_copy_bytes_ = 0;
  double tableau_copy_seconds_ = 0, equation_residual_ = 0;
  std::vector<int> basic_, position_;
  // status -1 at lower, +1 at upper, 0 free, 2 basic.
  std::vector<int> status_;
  std::vector<double> value_, dual_, lower_, upper_, weights_;
  // Equilibration changes only the ranking of eligible pivots. Ratios,
  // feasibility tolerances, arithmetic and published values stay unscaled.
  std::vector<double> pivot_scale_;
  std::vector<double> verified_col_dual_;
  std::vector<double> col_value_, row_value_, col_dual_, row_dual_;
  mutable std::vector<double> published_weights_;
  mutable std::vector<bool> verified_rows_;
  mutable bool factors_usable_ = true;
};
#endif
