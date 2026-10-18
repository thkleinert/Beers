// Independent dense revised dual-simplex warm-node prototype.
// Available under the MIT License; see LICENSE.
#ifndef LP_IFACE_PIN_NODE_REVISED_LP_H_
#define LP_IFACE_PIN_NODE_REVISED_LP_H_

#include <memory>

#include "lp_iface/LpSolverTypes.h"

// The original structural matrix is cached densely, but no transformed
// tableau or full inverse is constructed. An anchor basis is factored by
// LAPACK; its basic logical columns are eliminated analytically. Short eta
// updates retain the factors across bound edits and pivots. This object owns
// its numerical state, so the ordinary copy constructor gives a checkpoint.
// Compile with HBS_PIN_NODE_REVISED_LAPACK and link BLAS/LAPACK to enable it.
class PinNodeRevisedLp {
 public:
  static bool available();
  bool initialize(const LpModel& model, const LpBasis& basis,
                  const LpIndex* header,
                  const std::vector<double>& col_value,
                  const std::vector<double>& row_value,
                  const std::vector<double>& col_dual,
                  const std::vector<double>& row_dual, double primal_tol,
                  double dual_tol, double seconds = kLpInf,
                  const std::atomic<bool>* interrupt = nullptr);
  // A false return may have changed scratch state. Discard this state and
  // solve natively; the kernel makes no infeasibility or cutoff claims.
  bool repair(const double* col_lower, const double* col_upper,
              const double* row_lower, const double* row_upper,
              const LpSolveRequest& request, LpSolveResult& result);
  void getBasis(LpBasis& basis) const;
  bool sameBasis(const LpBasis& basis) const;
  LpBasisStatus colStatus(LpIndex col) const;
  LpBasisStatus rowStatus(LpIndex row) const;
  const LpIndex* header() const { return basic_.data(); }
  LpIndex numCols() const { return n_; }
  LpIndex numRows() const { return m_; }
  bool factorsUsable() const { return factors_usable_; }

  // Checked exports in the current basis order. inverseRow has m entries;
  // tableauRow has n structural entries; tableauColumn has m entries.
  bool inverseRow(LpIndex row, double* values) const;
  bool tableauRow(LpIndex row, double* values,
                  const double* inverse_row = nullptr) const;
  bool tableauColumn(LpIndex col, double* values) const;
  bool verifyInverseRow(LpIndex row) const;
  bool verifyTableauColumn(LpIndex col) const;

  const std::vector<double>& colValues() const { return col_value_; }
  const std::vector<double>& rowValues() const { return row_value_; }
  const std::vector<double>& colDuals() const { return col_dual_; }
  const std::vector<double>& rowDuals() const { return row_dual_; }
  std::vector<double>& mutableColValues() { return col_value_; }
  std::vector<double>& mutableColDuals() { return col_dual_; }
  // Reference-frame dual Devex is approximate, so no exact steepest-edge
  // weights or portable native weight payload are exported.
  const std::vector<double>& edgeWeights() const { return no_edge_weights_; }
  double objective() const { return objective_; }
  double density() const { return density_; }
  double operations() const { return operations_; }
  double verificationSeconds() const { return verification_seconds_; }
  LpCount pivots() const { return pivots_; }
  LpCount factorizations() const { return factorizations_; }
  LpCount certificateReuses() const { return certificate_reuses_; }
  LpCount fullVerifications() const { return full_verifications_; }
  LpCount devexResets() const { return devex_resets_; }
  LpCount pricedRowNonzeros() const { return priced_row_nonzeros_; }
  LpCount pricedRowPositions() const { return priced_row_positions_; }
  // Compatibility diagnostic: CSR/dense pricing visits no tiled panels.
  LpCount pricedTileEntries() const { return 0; }
  LpCount pricedCsrEntries() const { return priced_csr_entries_; }
  LpCount pricedDenseEntries() const { return priced_dense_entries_; }
  LpCount pricedCandidateCsrEntries() const { return priced_candidate_csr_entries_; }
  LpCount csrPricingCalls() const { return csr_pricing_calls_; }
  LpCount densePricingCalls() const { return dense_pricing_calls_; }
  LpCount pricedFullEntries() const { return priced_full_entries_; }
  // transpose=true measures BTRAN's structural-basis product; false FTRAN's.
  LpCount anchorProductInputNonzeros(bool transpose) const {
    return productStats(transpose).input_nonzeros;
  }
  LpCount anchorProductInputPositions(bool transpose) const {
    return productStats(transpose).input_positions;
  }
  LpCount anchorProductCandidateEntries(bool transpose) const {
    return productStats(transpose).candidate_entries;
  }
  LpCount anchorProductEntries(bool transpose) const {
    return productStats(transpose).processed_entries;
  }
  LpCount anchorProductFullEntries(bool transpose) const {
    return productStats(transpose).full_entries;
  }
  LpCount anchorProductSparseCalls(bool transpose) const {
    return productStats(transpose).sparse_calls;
  }
  LpCount anchorProductDenseCalls(bool transpose) const {
    return productStats(transpose).dense_calls;
  }
  // Successful anchors only. L excludes its implicit unit diagonal; U includes it.
  LpCount factorLowerNonzeros() const { return factor_lower_nonzeros_; }
  LpCount factorUpperNonzeros() const { return factor_upper_nonzeros_; }
  LpCount factorLowerPositions() const { return factor_lower_positions_; }
  LpCount factorUpperPositions() const { return factor_upper_positions_; }
  // Product-only diagnostic for differential controls of the pricing kernel.
  // It is not a basis/tableau certificate or an LpSolverInterface capability.
  bool priceForTesting(const std::vector<double>& inverse_row,
                       std::vector<double>& row) const;
  // Approximate pricing diagnostics only, never an exact-DSE export.
  const std::vector<double>& devexWeights() const { return devex_weights_; }
  int anchorRank() const { return factor_dim_; }
  size_t bytes() const;

 private:
  bool factorize();
  void resetDevexFrame();
  bool anchorSolve(bool transpose, std::vector<double>& rhs) const;
  void subtractAnchorProduct(bool transpose, const double* x, double* y) const;
  struct ProductStats {
    LpCount input_nonzeros = 0, input_positions = 0, candidate_entries = 0;
    LpCount processed_entries = 0, full_entries = 0;
    LpCount sparse_calls = 0, dense_calls = 0;
  };
  const ProductStats& productStats(bool transpose) const {
    return transpose ? btran_product_ : ftran_product_;
  }
  bool solveBasis(bool transpose, std::vector<double>& rhs) const;
  bool price(const std::vector<double>& inverse_row,
             std::vector<double>& row) const;
  bool recompute();
  bool verify(LpSolveResult& result);
  bool verifyCached(LpSolveResult& result);
  bool checkInverseRow(int row, const std::vector<double>& inverse) const;
  bool checkColumn(int col, const std::vector<double>& values) const;
  void invalidateExports();
  int move(int variable) const;
  bool finiteLower(double value) const { return value > -kLpInfiniteBound; }
  bool finiteUpper(double value) const { return value < kLpInfiniteBound; }

  struct OriginalData {
    LpModel model;
    std::vector<double> matrix, pricing_value;
    // CSR retains original CSC entries, including duplicate coefficients.
    // Exactly zero coefficients are omitted; no magnitude cutoff is used.
    std::vector<int> pricing_row_start, pricing_col;
  };
  struct AnchorData {
    std::vector<double> structural_basis, factor;
    std::vector<int> factor_pivots, structural_positions, missing_rows;
    std::vector<int> logical_position;
  };
  // A snapshot shares immutable model and factor data. A refactorization
  // creates a new anchor, leaving any saved parent anchor intact.
  std::shared_ptr<const OriginalData> original_;
  std::shared_ptr<const AnchorData> anchor_;
  int n_ = 0, m_ = 0, total_ = 0, factor_dim_ = 0;
  double sense_ = 1, primal_tol_ = 1e-7, dual_tol_ = 1e-7;
  double objective_ = 0, density_ = 0, verification_seconds_ = 0;
  mutable double operations_ = 0;
  mutable LpCount priced_row_nonzeros_ = 0, priced_row_positions_ = 0;
  mutable LpCount priced_csr_entries_ = 0, priced_dense_entries_ = 0;
  mutable LpCount priced_candidate_csr_entries_ = 0, priced_full_entries_ = 0;
  mutable LpCount csr_pricing_calls_ = 0, dense_pricing_calls_ = 0;
  mutable ProductStats btran_product_, ftran_product_;
  mutable std::vector<int> product_index_;
  LpCount factor_lower_nonzeros_ = 0, factor_upper_nonzeros_ = 0;
  LpCount factor_lower_positions_ = 0, factor_upper_positions_ = 0;
  LpCount pivots_ = 0, factorizations_ = 0, certificate_reuses_ = 0;
  LpCount full_verifications_ = 0, devex_resets_ = 0;
  bool certificate_valid_ = false;
  LpSolveResult certificate_;
  mutable bool factors_usable_ = false;
  std::vector<int> basic_, position_, status_;
  std::vector<double> value_, dual_, lower_, upper_;
  // Basis-position weights and a fixed reference set of variable IDs.
  // These belong to a checkpoint, not to the LU anchor, and survive refactors.
  std::vector<double> devex_weights_;
  std::vector<int> devex_reference_;
  // All dense matrices are column-major. The factor is only the square
  // structural minor left after removing basic identity columns.
  std::vector<int> eta_positions_;
  std::vector<double> eta_columns_;
  // Per-instance scratch: no allocation in an ordinary pivot.
  std::vector<double> row_, column_, rhs_;
  mutable std::vector<double> solve_work_, solve_small_;
  std::vector<double> col_value_, row_value_, col_dual_, row_dual_;
  // Mutable output overlays must not alter the independent cached costs
  // used to revalidate an unchanged point after a bound edit.
  std::vector<double> certified_col_dual_;
  std::vector<double> no_edge_weights_;
  mutable int inverse_cache_row_ = -1, column_cache_col_ = -1;
  mutable std::vector<double> inverse_cache_, column_cache_;
};
#endif
