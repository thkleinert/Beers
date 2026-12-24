// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The Beers LP engine as the simplex solver of a Highs object (see
// BeersSimplex.h)
#include "beers/lp_iface/BeersSimplex.h"

#include <cmath>

#include "beers/lp_data/Highs.h"
#include "lp_data/HighsLpSolverObject.h"
#include "lp_data/HighsModelUtils.h"
#include "util/HighsUtils.h"

void beers_simplex_detail::nonbasicStatusRule(
    const HighsLp& lp, const HighsIndexCollection& changed, const bool cols,
    HighsBasis& basis) {
  // The object's nonbasic status rule (Highs::setNonbasicStatusInterface)
  const std::vector<double>& lower = cols ? lp.col_lower_ : lp.row_lower_;
  const std::vector<double>& upper = cols ? lp.col_upper_ : lp.row_upper_;
  std::vector<HighsBasisStatus>& status =
      cols ? basis.col_status : basis.row_status;
  const HighsInt dim = cols ? lp.num_col_ : lp.num_row_;
  if (HighsInt(status.size()) != dim) return;
  HighsInt from_k, to_k;
  limits(changed, from_k, to_k);
  HighsInt set_from_ix, set_to_ix, ignore_from_ix, ignore_to_ix = -1;
  HighsInt current_set_entry = 0;
  for (HighsInt k = from_k; k <= to_k; k++) {
    updateOutInIndex(changed, set_from_ix, set_to_ix, ignore_from_ix,
                     ignore_to_ix, current_set_entry);
    for (HighsInt i = set_from_ix; i <= set_to_ix; i++) {
      if (status[i] == HighsBasisStatus::kBasic) continue;
      const double lo = lower[i], up = upper[i];
      HighsBasisStatus st = status[i];
      if (lo == up) {
        if (st == HighsBasisStatus::kNonbasic) st = HighsBasisStatus::kLower;
      } else if (!highs_isInfinity(-lo)) {
        if (!highs_isInfinity(up)) {
          if (st == HighsBasisStatus::kNonbasic)
            st = std::fabs(lo) < std::fabs(up) ? HighsBasisStatus::kLower
                                               : HighsBasisStatus::kUpper;
        } else {
          st = HighsBasisStatus::kLower;
        }
      } else if (!highs_isInfinity(up)) {
        st = HighsBasisStatus::kUpper;
      } else {
        st = HighsBasisStatus::kZero;
      }
      status[i] = st;
    }
    if (ignore_to_ix >= dim - 1) break;
  }
}

BeersSimplex::BeersSimplex()
    : routes_host_(*this), engine_(counts_, dual_ray_, primal_ray_) {
  dual_ray_.clear();
  primal_ray_.clear();
}

BeersSimplex::~BeersSimplex() = default;

// ---- Solves -------------------------------------------------------------------

HighsStatus BeersSimplex::solve(HighsLpSolverObject& solver_object,
                                const BeersSimplexSolveKind kind) {
  // A skeleton solve outside resolve on an LP whose routes hold a state:
  // they hand it over first (as for any request they do not take)
  routes_host_.handOverLive();
  ++counts_.solves;
  ++counts_.kinds[int(kind)];
  // Ray records describe the last answer only
  clearRayRecords();
  return engine_.solve(solver_object, kind);
}

HighsStatus BeersSimplex::resolve(BeersSimplexResolveState& state,
                                  const BeersSimplexRequest& request) {
  note_ = BeersSimplexAnswerNote();
  // An LP object with routes: they see every request first
  if (routes_host_.routes()) return routes_host_.resolve(state, request);
  // Ray records describe the last answer only (the skeleton's solve
  // clears them again)
  clearRayRecords();
  if (!state.direct_path_admissible) {
    ++counts_.skeleton;
    return request.entry == BeersSimplexEntry::kRun ? state.highs.run()
                                                    : state.highs.optimizeLp();
  }
  return engine_.directResolve(state, request);
}

void BeersSimplex::exportParts(uint8_t parts, HighsSolution& solution,
                               HighsBasis& basis) {
  ++counts_.exports;
  // The parts the routes answer: their current state's; the others from
  // the direct path's held answer
  parts = routes_host_.exportRouted(parts, solution, basis);
  engine_.exportHeld(parts, solution, basis);
}

void BeersSimplex::clear() { engine_.clear(); }

void BeersSimplex::invalidate() { engine_.invalidate(); }

void BeersSimplex::setLpName(const std::string& /*name*/) {}

bool BeersSimplex::pivotThresholdAfterSolve(double& /*threshold*/) const {
  return false;
}

// ---- The object's edits: the own engine first, then the routes -----------------

void BeersSimplex::onAddCols(const HighsLp& lp, const HighsBasis&,
                             const HighsSparseMatrix& new_cols) {
  engine_.structuralEdit();
  routes_host_.afterAddCols(lp, new_cols);
}
void BeersSimplex::onAddRows(const HighsLp& lp, const HighsBasis&,
                             const HighsSparseMatrix& new_rows) {
  // The routes first; then the rows are appended in place to the own
  // engine's loaded LP, or it reloads
  routes_host_.afterAddRows(lp, new_rows);
  engine_.appendRows(lp, new_rows);
}
void BeersSimplex::onDeleteCols(const HighsLp& lp,
                                const HighsIndexCollection& deleted) {
  engine_.structuralEdit();
  routes_host_.afterDeleteCols(lp, deleted);
}
void BeersSimplex::onDeleteRows(const HighsLp& lp,
                                const HighsIndexCollection& deleted) {
  engine_.structuralEdit();
  routes_host_.afterDeleteRows(lp, deleted);
}
void BeersSimplex::onChangeCoefficient(const HighsLp& lp, HighsInt row,
                                       HighsInt col, double) {
  engine_.structuralEdit();
  routes_host_.afterChangeCoefficient(lp, row, col);
}
void BeersSimplex::onScaleCol(const HighsLp&, HighsInt, double) {
  engine_.structuralEdit();
  routes_host_.afterScale();
}
void BeersSimplex::onScaleRow(const HighsLp&, HighsInt, double) {
  engine_.structuralEdit();
  routes_host_.afterScale();
}
void BeersSimplex::onChangeCosts(const HighsLp& lp,
                                 const HighsIndexCollection& changed,
                                 const HighsInt* order) {
  engine_.noteEdits(2, lp, changed);
  routes_host_.afterChangeCosts(lp, changed, order);
}
void BeersSimplex::onChangeColBounds(const HighsLp& lp, const HighsBasis&,
                                     const HighsIndexCollection& changed,
                                     const HighsInt* order) {
  engine_.noteEdits(0, lp, changed);
  heldBoundEdit(changed, true);
  routes_host_.afterChangeBounds(lp, changed, order, true);
}
void BeersSimplex::onChangeRowBounds(const HighsLp& lp, const HighsBasis&,
                                     const HighsIndexCollection& changed,
                                     const HighsInt* order) {
  engine_.noteEdits(1, lp, changed);
  heldBoundEdit(changed, false);
  routes_host_.afterChangeBounds(lp, changed, order, false);
}
void BeersSimplex::onBoundsRepaired(const HighsLp& lp, const HighsBasis& basis,
                                    const std::vector<HighsInt>& cols,
                                    const std::vector<HighsInt>& rows) {
  // Bound edits of the repaired entries: the routes' states, kept starts
  // and saved iterate stay, as for any bound edit
  if (!cols.empty()) {
    HighsIndexCollection changed;
    create(changed, HighsInt(cols.size()), cols.data(), lp.num_col_);
    onChangeColBounds(lp, basis, changed, cols.data());
  }
  if (!rows.empty()) {
    HighsIndexCollection changed;
    create(changed, HighsInt(rows.size()), rows.data(), lp.num_row_);
    onChangeRowBounds(lp, basis, changed, rows.data());
  }
}

void BeersSimplex::heldBoundEdit(const HighsIndexCollection& changed,
                                 const bool cols) {
  // A basis the direct path holds back takes the object's rule for the
  // new bounds, as the object's own basis would (it leaves a pending basis
  // to this implementation)
  if (!pending_ || !(*pending_ & kBeersSimplexPartBasis) ||
      (routes_host_.pending() & kBeersSimplexPartBasis) ||
      !engine_.heldBasis().valid)
    return;
  beers_simplex_detail::nonbasicStatusRule(*lp_, changed, cols,
                                           engine_.heldBasis());
}

void BeersSimplex::onLpRewritten() {
  // A reload, keeping the ray records: the object's rewrites around a
  // solve (restoring infinite costs, unscaling) leave its answer standing
  engine_.lpRewritten();
  routes_host_.afterLpRewritten();
}

void BeersSimplex::onNewBasis() {
  engine_.newBasis();
  clearRayRecords();
  routes_host_.afterNewBasis();
}

HighsStatus BeersSimplex::formBasisAndFactor(HighsLpSolverObject& solver_object,
                                             const bool only_from_known_basis) {
  // An alien basis set from outside: the routes are offered it first; a
  // pending engine of theirs repairs it at its next solve. Taken, the
  // object's copy is no longer alien: the routes hold the basis, and the
  // copy is the stand-in that syncObject resets (as an install's repair
  // clears the flag)
  if (routes_host_.offerForFactor(solver_object.basis_,
                                  only_from_known_basis)) {
    solver_object.basis_.alien = false;
    return HighsStatus::kOk;
  }
  return engine_.installBasis(solver_object.lp_, solver_object.options_,
                              solver_object.basis_);
}

// ---- Binding, class, settings ---------------------------------------------------

void BeersSimplex::bind(const BeersSimplexObject& object) {
  highs_ = &object.highs;
  lp_ = &object.lp;
  options_ = &object.options;
  model_status_ = &object.model_status;
  solution_ = &object.solution;
  basis_ = &object.basis;
  pending_ = &object.pending_parts;
  presolve_work_ = &object.presolve_work;
}

void BeersSimplex::setClass(const BeersSimplexClass& cls) {
  if (!highs_) return;
  routes_host_.setClass(cls);
}

bool BeersSimplex::takesHints(const uint32_t hints) const {
  return routes_host_.takesHints(hints);
}

// ---- Reads of the answer ----------------------------------------------------------

const std::vector<double>* BeersSimplex::answerVector(const int which) const {
  const uint8_t part = which == 0 || which == 2 ? kBeersSimplexPartPrimal
                                                : kBeersSimplexPartDual;
  if (routes_host_.routes() && (routes_host_.pending() & part))
    return routes_host_.routes()->vector(which);
  const HighsSolution& held = engine_.heldSolution();
  switch (which) {
    case 0:
      return &held.col_value;
    case 1:
      return &held.col_dual;
    case 2:
      return &held.row_value;
    default:
      return &held.row_dual;
  }
}

std::vector<double>* BeersSimplex::mutableAnswerVector(const int which) {
  return routes_host_.mutableAnswerVector(which);
}

bool BeersSimplex::answerObjective(double& value) const {
  return routes_host_.answerObjective(value);
}

// ---- Bases, starts and the routes' other services ---------------------------------

bool BeersSimplex::basisTag(BeersSimplexStartTag& tag, bool& held) {
  return routes_host_.basisTag(tag, held);
}

void BeersSimplex::beginBasisOffer(const BeersSimplexStartTag& tag,
                                   const HighsBasis& basis) {
  routes_host_.beginBasisOffer(tag, basis);
}

void BeersSimplex::endBasisOffer() { routes_host_.endBasisOffer(); }

bool BeersSimplex::readOwnBasis(LpBasis& basis, const bool handed_out) {
  return routes_host_.readOwnBasis(basis, handed_out);
}

bool BeersSimplex::ownBasisStatus(const HighsInt var,
                                  HighsBasisStatus& status) const {
  return routes_host_.ownBasisStatus(var, status);
}

bool BeersSimplex::ownBasisBasic(const HighsInt var, bool& basic) const {
  return routes_host_.ownBasisBasic(var, basic);
}

bool BeersSimplex::beginOwnBasisOffer(const LpBasis& basis,
                                      HighsBasis& converted,
                                      bool& consistent) {
  return routes_host_.beginOwnBasisOffer(basis, converted, consistent);
}

void BeersSimplex::keepStart(BeersSimplexStartTag& tag) {
  routes_host_.keepStart(tag);
}

void BeersSimplex::releaseStart(const BeersSimplexStartTag& tag) {
  routes_host_.releaseStart(tag);
}

void BeersSimplex::preferStart(const BeersSimplexStartTag& tag) {
  routes_host_.preferStart(tag);
}

size_t BeersSimplex::retainedBytes() const {
  return routes_host_.retainedBytes();
}

HighsStatus BeersSimplex::putRetainedIterate(const uint32_t hints) {
  return routes_host_.putRetainedIterate(hints);
}

bool BeersSimplex::retainedIterateSaved() const {
  return routes_host_.hintedIterateSaved();
}

void BeersSimplex::deferDualExport() { routes_host_.deferDualExport(); }

void BeersSimplex::shareFrom(BeersSimplexRetainedState& source) {
  BeersSimplex* other = dynamic_cast<BeersSimplex*>(&source);
  if (!other || !other->routes() || !routes()) return;
  other->routes()->copySwitchesTo(*routes());
}

void BeersSimplex::dropRetainedStates() { routes_host_.dropRetainedStates(); }

// The factory the object builds its simplex solver with under
// bilevel_simplex_solver = beers-lp (BeersSimplexSolver.h: the hook holds
// it from the start of the program).
BeersSimplexSolver* createBeersSimplex() { return new BeersSimplex(); }
