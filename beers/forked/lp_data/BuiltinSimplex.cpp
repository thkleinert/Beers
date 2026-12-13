// The built-in simplex (HEkk) behind BeersSimplexSolver
// Available under the MIT License; see LICENSE.
#include "lp_data/BuiltinSimplex.h"

#include "Beers.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "lp_data/BeersSolution.h"
#include "simplex/HApp.h"
#include "util/BeersUtils.h"

namespace {

// The nonbasic move of a nonbasic variable with the given bounds and
// basis status. A row's move is the opposite of a column's: the
// simplex works with the row's logical, whose sign is reversed.
int8_t nonbasicMove(const double lower, const double upper,
                    const BeersBasisStatus status, const bool column) {
  const int8_t up = column ? kNonbasicMoveUp : kNonbasicMoveDn;
  const int8_t down = column ? kNonbasicMoveDn : kNonbasicMoveUp;
  if (lower == upper) return kNonbasicMoveZe;
  if (!beers_isInfinity(-lower)) {
    // Boxed: the status says at which bound; else at the lower bound
    if (!beers_isInfinity(upper))
      return status == BeersBasisStatus::kLower ? up : down;
    return up;
  }
  // At the upper bound, or free
  if (!beers_isInfinity(upper)) return down;
  return kNonbasicMoveZe;
}

}  // namespace

BeersStatus BuiltinSimplex::solve(BeersLpSolverObject& solver_object,
                                BeersSimplexSolveKind /*kind*/) {
  assert(&solver_object.ekk_instance_ == &ekk_instance_);
  // Every built-in simplex solve is counted in the route tally (the
  // solving report's built-in simplex row).
  const BeersInt iterations_before =
      solver_object.beers_info_.simplex_iteration_count;
  const BeersStatus call_status = solveLpSimplex(solver_object);
  lpRouteTallyBuiltinSimplex(
      solver_object.beers_info_.simplex_iteration_count - iterations_before);
  return call_status;
}

BeersStatus BuiltinSimplex::resolve(BeersSimplexResolveState& state,
                                  const BeersSimplexRequest& request) {
  // The built-in's wrapper is the object's own skeleton: its limits are
  // in the options, and every part of its answer is written.
  resolve_count_++;
  last_request_ = request;
  last_direct_path_admissible_ = state.direct_path_admissible;
  return request.entry == BeersSimplexEntry::kRun ? state.beers.run()
                                                  : state.beers.optimizeLp();
}

void BuiltinSimplex::exportParts(uint8_t /*parts*/, BeersSolution& /*solution*/,
                               BeersBasis& /*basis*/) {
  export_count_++;
  assert(false);
}

void BuiltinSimplex::clear() { ekk_instance_.clear(); }

void BuiltinSimplex::invalidate() { ekk_instance_.invalidate(); }

void BuiltinSimplex::setLpName(const std::string& name) {
  ekk_instance_.lp_name_ = name;
}

bool BuiltinSimplex::pivotThresholdAfterSolve(double& threshold) const {
  if (!ekk_instance_.status_.initialised_for_solve) return false;
  threshold = ekk_instance_.info_.factor_pivot_threshold;
  return true;
}

void BuiltinSimplex::onAddCols(const BeersLp& lp, const BeersBasis& basis,
                             const BeersSparseMatrix& new_cols) {
  const BeersInt num_new_col = new_cols.num_col_;
  if (basis.useful && num_new_col > 0 && ekk_instance_.status_.has_basis) {
    // Extend the simplex basis by the new columns, nonbasic as in the
    // object's basis, and shift the logicals behind them
    SimplexBasis& simplex_basis = ekk_instance_.basis_;
    const BeersInt num_col = lp.num_col_ - num_new_col;
    const BeersInt num_row = lp.num_row_;
    const BeersInt new_num_tot = lp.num_col_ + num_row;
    simplex_basis.nonbasicFlag_.resize(new_num_tot);
    simplex_basis.nonbasicMove_.resize(new_num_tot);
    for (BeersInt iRow = num_row - 1; iRow >= 0; iRow--) {
      if (simplex_basis.basicIndex_[iRow] >= num_col)
        simplex_basis.basicIndex_[iRow] += num_new_col;
      simplex_basis.nonbasicFlag_[lp.num_col_ + iRow] =
          simplex_basis.nonbasicFlag_[num_col + iRow];
      simplex_basis.nonbasicMove_[lp.num_col_ + iRow] =
          simplex_basis.nonbasicMove_[num_col + iRow];
    }
    for (BeersInt iCol = num_col; iCol < lp.num_col_; iCol++) {
      simplex_basis.nonbasicFlag_[iCol] = kNonbasicFlagTrue;
      simplex_basis.nonbasicMove_[iCol] =
          nonbasicMove(lp.col_lower_[iCol], lp.col_upper_[iCol],
                       basis.col_status[iCol], true);
    }
  }
  ekk_instance_.addCols(lp, new_cols);
}

void BuiltinSimplex::onAddRows(const BeersLp& lp, const BeersBasis& basis,
                             const BeersSparseMatrix& new_rows) {
  const BeersInt num_new_row = new_rows.num_row_;
  if (basis.useful && num_new_row > 0 && ekk_instance_.status_.has_basis) {
    // Extend the simplex basis by the new rows' logicals, basic
    SimplexBasis& simplex_basis = ekk_instance_.basis_;
    const BeersInt num_row = lp.num_row_ - num_new_row;
    const BeersInt new_num_tot = lp.num_col_ + lp.num_row_;
    simplex_basis.nonbasicFlag_.resize(new_num_tot);
    simplex_basis.nonbasicMove_.resize(new_num_tot);
    simplex_basis.basicIndex_.resize(lp.num_row_);
    for (BeersInt iRow = num_row; iRow < lp.num_row_; iRow++) {
      simplex_basis.nonbasicFlag_[lp.num_col_ + iRow] = kNonbasicFlagFalse;
      simplex_basis.nonbasicMove_[lp.num_col_ + iRow] = 0;
      simplex_basis.basicIndex_[iRow] = lp.num_col_ + iRow;
    }
  }
  ekk_instance_.addRows(lp, new_rows);
}

void BuiltinSimplex::onDeleteCols(const BeersLp& /*lp*/,
                                const BeersIndexCollection& deleted) {
  ekk_instance_.deleteCols(deleted);
}

void BuiltinSimplex::onDeleteRows(const BeersLp& /*lp*/,
                                const BeersIndexCollection& deleted) {
  ekk_instance_.deleteRows(deleted);
}

void BuiltinSimplex::onChangeCosts(const BeersLp& /*lp*/,
                                 const BeersIndexCollection& /*changed*/,
                                 const BeersInt* /*order*/) {
  ekk_instance_.updateStatus(LpAction::kNewCosts);
}

void BuiltinSimplex::onChangeColBounds(const BeersLp& lp,
                                     const BeersBasis& basis,
                                     const BeersIndexCollection& changed,
                                     const BeersInt* /*order*/) {
  setNonbasicMoves(lp, basis, changed, true);
  ekk_instance_.updateStatus(LpAction::kNewBounds);
}

void BuiltinSimplex::onChangeRowBounds(const BeersLp& lp,
                                     const BeersBasis& basis,
                                     const BeersIndexCollection& changed,
                                     const BeersInt* /*order*/) {
  setNonbasicMoves(lp, basis, changed, false);
  ekk_instance_.updateStatus(LpAction::kNewBounds);
}

void BuiltinSimplex::onChangeCoefficient(const BeersLp& /*lp*/,
                                       BeersInt /*row*/,
                                       BeersInt /*col*/,
                                       double /*value*/) {
  // Treated as if it were a new row
  ekk_instance_.updateStatus(LpAction::kNewRows);
}

void BuiltinSimplex::onScaleCol(const BeersLp& /*lp*/, BeersInt col,
                              double scale_value) {
  const BeersSimplexStatus& simplex_status = ekk_instance_.status_;
  if (simplex_status.initialised_for_solve && scale_value < 0 &&
      simplex_status.has_basis) {
    // Negative, so flip any nonbasic move
    std::vector<int8_t>& move = ekk_instance_.basis_.nonbasicMove_;
    if (move[col] == kNonbasicMoveUp) {
      move[col] = kNonbasicMoveDn;
    } else if (move[col] == kNonbasicMoveDn) {
      move[col] = kNonbasicMoveUp;
    }
  }
  ekk_instance_.updateStatus(LpAction::kScaledCol);
}

void BuiltinSimplex::onScaleRow(const BeersLp& lp, BeersInt row,
                              double scale_value) {
  const BeersSimplexStatus& simplex_status = ekk_instance_.status_;
  if (simplex_status.initialised_for_solve && scale_value < 0 &&
      simplex_status.has_basis) {
    // Negative, so flip any nonbasic move
    std::vector<int8_t>& move = ekk_instance_.basis_.nonbasicMove_;
    const BeersInt var = lp.num_col_ + row;
    if (move[var] == kNonbasicMoveUp) {
      move[var] = kNonbasicMoveDn;
    } else if (move[var] == kNonbasicMoveDn) {
      move[var] = kNonbasicMoveUp;
    }
  }
  ekk_instance_.updateStatus(LpAction::kScaledRow);
}

void BuiltinSimplex::onNewBasis() {
  // Clear any simplex basis
  ekk_instance_.updateStatus(LpAction::kNewBasis);
}

void BuiltinSimplex::setNonbasicMoves(const BeersLp& lp,
                                    const BeersBasis& basis,
                                    const BeersIndexCollection& changed,
                                    const bool columns) {
  if (!basis.valid || !ekk_instance_.status_.has_basis) return;
  SimplexBasis& simplex_basis = ekk_instance_.basis_;
  const BeersInt ix_dim = columns ? lp.num_col_ : lp.num_row_;
  const BeersInt var_offset = columns ? 0 : lp.num_col_;
  const std::vector<double>& lower = columns ? lp.col_lower_ : lp.row_lower_;
  const std::vector<double>& upper = columns ? lp.col_upper_ : lp.row_upper_;
  const std::vector<BeersBasisStatus>& status =
      columns ? basis.col_status : basis.row_status;
  BeersInt from_k;
  BeersInt to_k;
  limits(changed, from_k, to_k);
  BeersInt set_from_ix;
  BeersInt set_to_ix;
  BeersInt ignore_from_ix;
  BeersInt ignore_to_ix = -1;
  BeersInt current_set_entry = 0;
  for (BeersInt k = from_k; k <= to_k; k++) {
    updateOutInIndex(changed, set_from_ix, set_to_ix, ignore_from_ix,
                     ignore_to_ix, current_set_entry);
    for (BeersInt ix = set_from_ix; ix <= set_to_ix; ix++) {
      if (status[ix] == BeersBasisStatus::kBasic) continue;
      simplex_basis.nonbasicFlag_[var_offset + ix] = kNonbasicFlagTrue;
      simplex_basis.nonbasicMove_[var_offset + ix] =
          nonbasicMove(lower[ix], upper[ix], status[ix], columns);
    }
    if (ignore_to_ix >= ix_dim - 1) break;
  }
}

// The built-in's basis install and factor (declared in BeersSolution.h,
// where solveLpSimplex finds it)
BeersStatus formSimplexLpBasisAndFactorReturn(
    const BeersStatus return_status, BeersLpSolverObject& solver_object) {
  BeersLp& lp = solver_object.lp_;
  BeersLp& ekk_lp = solver_object.ekk_instance_.lp_;
  if (lp.is_moved_) lp.moveBackLpAndUnapplyScaling(ekk_lp);
  return return_status;
}

BeersStatus formSimplexLpBasisAndFactor(BeersLpSolverObject& solver_object,
                                        const bool only_from_known_basis) {
  // Ideally, forms a SimplexBasis from the BeersBasis in the
  // BeersLpSolverObject
  //
  // If only_from_known_basis is true and
  // initialiseSimplexLpBasisAndFactor finds that there is no simplex
  // basis, then its error return is passed down
  //
  // If only_from_known_basis is false, then the basis is completed
  // with logicals if it is rank deficient (from singularity or being
  // incomplete)
  //
  BeersStatus return_status = BeersStatus::kOk;
  BeersStatus call_status;
  BeersLp& lp = solver_object.lp_;
  BeersBasis& basis = solver_object.basis_;
  BeersOptions& options = solver_object.options_;
  HEkk& ekk_instance = solver_object.ekk_instance_;
  BeersSimplexStatus& ekk_status = ekk_instance.status_;
  lp.ensureColwise();
  const bool passed_scaled = lp.is_scaled_;
  // Consider scaling the LP
  if (!passed_scaled) considerScaling(options, lp);
  const bool check_basis = basis.alien || (!basis.valid && basis.useful);
  if (check_basis) {
    // The basis needs to be checked for rank deficiency, and possibly
    // completed if it is rectangular
    //
    // If it's not valid but useful, but not alien,
    // accommodateAlienBasis will assert, so make the basis alien
    basis.alien = true;
    assert(!only_from_known_basis);
    accommodateAlienBasis(solver_object);
    basis.alien = false;
    // Unapply any scaling used only for factorization to check and
    // complete the basis
    if (!passed_scaled) lp.unapplyScale();
    // Check that any scaling the LP arrived with has not been removed
    assert(lp.is_scaled_ == passed_scaled);
    return BeersStatus::kOk;
  }
  // Move the BeersLpSolverObject's LP to EKK
  ekk_instance.moveLp(solver_object);
  if (!ekk_status.has_basis) {
    // The Ekk instance has no simplex basis, so pass the HiGHS basis
    BeersStatus call_status = ekk_instance.setBasis(basis);
    return_status = interpretCallStatus(options.log_options, call_status,
                                        return_status, "setBasis");
    if (return_status == BeersStatus::kError)
      return formSimplexLpBasisAndFactorReturn(return_status, solver_object);
  }
  // Now form the invert
  assert(ekk_status.has_basis);
  call_status =
      ekk_instance.initialiseSimplexLpBasisAndFactor(only_from_known_basis);
  // If the current basis cannot be inverted, return an error
  if (call_status != BeersStatus::kOk)
    return formSimplexLpBasisAndFactorReturn(BeersStatus::kError,
                                             solver_object);
  // Once the invert is formed, move back the LP and remove any scaling.
  return formSimplexLpBasisAndFactorReturn(BeersStatus::kOk, solver_object);
}

BeersStatus BuiltinSimplex::formBasisAndFactor(BeersLpSolverObject& solver_object,
                                             bool only_from_known_basis) {
  assert(&solver_object.ekk_instance_ == &ekk_instance_);
  return formSimplexLpBasisAndFactor(solver_object, only_from_known_basis);
}

bool BuiltinSimplex::hasInvert() const {
  return ekk_instance_.status_.has_invert;
}

const BeersInt* BuiltinSimplex::basicIndex() const {
  assert(ekk_instance_.status_.has_invert);
  return ekk_instance_.basis_.basicIndex_.data();
}

bool BuiltinSimplex::isNonbasic(BeersInt var) const {
  return ekk_instance_.basis_.nonbasicFlag_[var] == kNonbasicFlagTrue;
}

void BuiltinSimplex::basisSolve(const BeersLp& lp, HVector& vector,
                              bool transpose) {
  // The simplex NLA may need the pointer to its LP to be refreshed so
  // that it can use its scale factors
  ekk_instance_.setNlaPointersForLpAndScale(lp);
  const double expected_density = 1;
  if (transpose) {
    ekk_instance_.btran(vector, expected_density);
  } else {
    ekk_instance_.ftran(vector, expected_density);
  }
}

void BuiltinSimplex::basisInverseRow(const BeersLp& lp, BeersInt row,
                                   double value, HVector& row_ep) {
  ekk_instance_.setNlaPointersForLpAndScale(lp);
  row_ep.clear();
  row_ep.count = 1;
  row_ep.index[0] = row;
  row_ep.array[row] = value;
  row_ep.packFlag = true;
  ekk_instance_.btran(row_ep, ekk_instance_.info_.row_ep_density);
}

double BuiltinSimplex::basisCondition(const BeersLp& lp, bool exact,
                                    bool report) const {
  return ekk_instance_.computeBasisCondition(lp, exact, report);
}

BeersRayRecord& BuiltinSimplex::dualRayRecord() {
  return ekk_instance_.dual_ray_record_;
}

BeersRayRecord& BuiltinSimplex::primalRayRecord() {
  return ekk_instance_.primal_ray_record_;
}

void BuiltinSimplex::clearRayRecords() { ekk_instance_.clearRayRecords(); }

bool BuiltinSimplex::hasIterateToGet() const {
  return ekk_instance_.status_.initialised_for_new_lp;
}

void BuiltinSimplex::putIterate() { ekk_instance_.putIterate(); }

BeersStatus BuiltinSimplex::getIterate(BeersLp& lp, BeersBasis& basis) {
  BeersStatus call_status = ekk_instance_.getIterate();
  if (call_status != BeersStatus::kOk) return call_status;
  basis = ekk_instance_.getBeersBasis(lp);
  return BeersStatus::kOk;
}

const double* BuiltinSimplex::dualEdgeWeights() const {
  return ekk_instance_.status_.has_dual_steepest_edge_weights
             ? ekk_instance_.dual_edge_weight_.data()
             : nullptr;
}

double BuiltinSimplex::cumulativeSyntheticTick() const {
  return ekk_instance_.cumulativeSyntheticTick();
}

double BuiltinSimplex::cumulativeBuildSyntheticTick() const {
  return ekk_instance_.cumulativeBuildSyntheticTick();
}

double BuiltinSimplex::cumulativeScanWork() const {
  return ekk_instance_.cumulativeScanWork();
}

const BeersSimplexStats& BuiltinSimplex::stats() const {
  return ekk_instance_.getSimplexStats();
}

void BuiltinSimplex::reportStats(FILE* file) const {
  ekk_instance_.reportSimplexStats(file);
}

bool BuiltinSimplex::retainedDataOk(const BeersLp& lp) const {
  return ekk_instance_.debugRetainedDataOk(lp) !=
         BeersDebugStatus::kLogicalError;
}

bool BuiltinSimplex::factorRowCompatible(BeersInt num_row) const {
  return !ekk_instance_.status_.has_nla ||
         ekk_instance_.lpFactorRowCompatible(num_row);
}

void BuiltinSimplex::dualRaySparse(const BeersLp& lp, HVector& row_ep) {
  const BeersRayRecord& dual_ray = ekk_instance_.dual_ray_record_;
  basisInverseRow(lp, dual_ray.index, dual_ray.sign, row_ep);
}

namespace {
BeersStatus engineUnregistered(const BeersOptions& options) {
  beersLogUser(options.log_options, BeersLogType::kError,
               "bilevel_simplex_solver = beers-lp, but no Beers LP engine is "
               "registered with this library: no simplex solve\n");
  return BeersStatus::kError;
}
}  // namespace

BeersStatus BeersSimplexUnregistered::solve(BeersLpSolverObject& solver_object,
                                            BeersSimplexSolveKind /*kind*/) {
  solver_object.model_status_ = BeersModelStatus::kSolveError;
  return engineUnregistered(solver_object.options_);
}

BeersStatus BeersSimplexUnregistered::resolve(
    BeersSimplexResolveState& state, const BeersSimplexRequest& request) {
  // The skeleton reaches solve(), which fails; a direct answer is never
  // offered (mayAnswerDirectly is the built-in's: false)
  return BuiltinSimplex::resolve(state, request);
}

BeersStatus BeersSimplexUnregistered::formBasisAndFactor(
    BeersLpSolverObject& solver_object, bool /*only_from_known_basis*/) {
  return engineUnregistered(solver_object.options_);
}
