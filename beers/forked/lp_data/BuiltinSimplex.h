// The built-in simplex (HEkk) behind BeersSimplexSolver
// Available under the MIT License; see LICENSE.
#ifndef LP_DATA_BEERS_SIMPLEX_H_
#define LP_DATA_BEERS_SIMPLEX_H_

#include "lp_data/BeersSimplexSolver.h"

class HEkk;

// Forwards every call to the HEkk instance of the owning Beers object,
// which outlives this wrapper. It keeps no state of its own.
class BuiltinSimplex : public BeersSimplexSolver {
 public:
  explicit BuiltinSimplex(HEkk& ekk_instance)
      : ekk_instance_(ekk_instance) {}

  BeersStatus solve(BeersLpSolverObject& solver_object,
                    BeersSimplexSolveKind kind) override;
  bool mayAnswerDirectly() const override { return false; }
  // Exactly the object's run() or optimizeLp(), as request.entry says
  BeersStatus resolve(BeersSimplexResolveState& state,
                      const BeersSimplexRequest& request) override;
  // Never called: the built-in holds no part back (counted, so that a
  // test sees a hook that fires wrongly)
  void exportParts(uint8_t parts, BeersSolution& solution,
                   BeersBasis& basis) override;

  // For inspection: the calls of resolve and exportParts so far, and
  // the last completed request and direct-path decision resolve got
  int64_t resolveCount() const { return resolve_count_; }
  int64_t exportCount() const { return export_count_; }
  const BeersSimplexRequest& lastRequest() const { return last_request_; }
  bool lastDirectPathAdmissible() const {
    return last_direct_path_admissible_;
  }
  void clear() override;
  void invalidate() override;
  void setLpName(const std::string& name) override;
  bool pivotThresholdAfterSolve(double& threshold) const override;

  void onAddCols(const BeersLp& lp, const BeersBasis& basis,
                 const BeersSparseMatrix& new_cols) override;
  void onAddRows(const BeersLp& lp, const BeersBasis& basis,
                 const BeersSparseMatrix& new_rows) override;
  void onDeleteCols(const BeersLp& lp,
                    const BeersIndexCollection& deleted) override;
  void onDeleteRows(const BeersLp& lp,
                    const BeersIndexCollection& deleted) override;
  void onChangeCosts(const BeersLp& lp, const BeersIndexCollection& changed,
                     const BeersInt* order) override;
  void onChangeColBounds(const BeersLp& lp, const BeersBasis& basis,
                         const BeersIndexCollection& changed,
                         const BeersInt* order) override;
  void onChangeRowBounds(const BeersLp& lp, const BeersBasis& basis,
                         const BeersIndexCollection& changed,
                         const BeersInt* order) override;
  void onChangeCoefficient(const BeersLp& lp, BeersInt row, BeersInt col,
                           double value) override;
  void onScaleCol(const BeersLp& lp, BeersInt col,
                  double scale_value) override;
  void onScaleRow(const BeersLp& lp, BeersInt row,
                  double scale_value) override;
  void onNewBasis() override;
  void onLpRewritten() override {}

  BeersStatus formBasisAndFactor(BeersLpSolverObject& solver_object,
                                 bool only_from_known_basis) override;
  bool hasInvert() const override;
  const BeersInt* basicIndex() const override;
  bool isNonbasic(BeersInt var) const override;
  void basisSolve(const BeersLp& lp, HVector& vector, bool transpose) override;
  void basisInverseRow(const BeersLp& lp, BeersInt row, double value,
                       HVector& row_ep) override;
  void dualRaySparse(const BeersLp& lp, HVector& row_ep) override;
  double basisCondition(const BeersLp& lp, bool exact,
                        bool report) const override;

  BeersRayRecord& dualRayRecord() override;
  BeersRayRecord& primalRayRecord() override;
  void clearRayRecords() override;

  bool hasIterateToGet() const override;
  void putIterate() override;
  BeersStatus getIterate(BeersLp& lp, BeersBasis& basis) override;
  const double* dualEdgeWeights() const override;

  double cumulativeSyntheticTick() const override;
  double cumulativeBuildSyntheticTick() const override;
  double cumulativeScanWork() const override;
  const BeersSimplexStats& stats() const override;
  void reportStats(FILE* file) const override;

  bool retainedDataOk(const BeersLp& lp) const override;
  bool factorRowCompatible(BeersInt num_row) const override;

 private:
  // Keeps the simplex basis's nonbasic moves in step with the object's
  // basis statuses after a bound change
  void setNonbasicMoves(const BeersLp& lp, const BeersBasis& basis,
                        const BeersIndexCollection& changed, bool columns);

  HEkk& ekk_instance_;
  int64_t resolve_count_ = 0;
  int64_t export_count_ = 0;
  BeersSimplexRequest last_request_;
  bool last_direct_path_admissible_ = false;
};

// The simplex solver of an object whose bilevel_simplex_solver selects
// the engine while no engine factory is registered: every solve, resolve
// and basis install fails with an error and a log line, so that no solve
// silently goes to the built-in simplex. The object replaces it with the
// engine at its next solve once a factory is registered.
class BeersSimplexUnregistered : public BuiltinSimplex {
 public:
  using BuiltinSimplex::BuiltinSimplex;
  BeersStatus solve(BeersLpSolverObject& solver_object,
                    BeersSimplexSolveKind kind) override;
  BeersStatus resolve(BeersSimplexResolveState& state,
                      const BeersSimplexRequest& request) override;
  BeersStatus formBasisAndFactor(BeersLpSolverObject& solver_object,
                                 bool only_from_known_basis) override;
};

#endif  // LP_DATA_BEERS_SIMPLEX_H_
