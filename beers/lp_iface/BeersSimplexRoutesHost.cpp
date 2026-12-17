// The routes-host part of the engine implementation of the simplex solver
// (see BeersSimplexRoutesHost.h)
// Available under the MIT License; see LICENSE.
#include "beers/lp_iface/BeersSimplexRoutesHost.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

#include "Highs.h"
#include "beers/lp_iface/BeersHighsConversions.h"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "beers/lp_iface/LpEngineConventions.h"
#include "lp_data/HighsLpSolverObject.h"
#include "lp_data/HighsModelUtils.h"
#include "lp_data/HighsSolution.h"
#include "presolve/PresolveComponent.h"
#include "util/HighsUtils.h"

namespace beers_simplex_detail {

// The deletion mask of an index collection (num entries before the
// deletion).
void deletionMask(const HighsIndexCollection& c, HighsInt num,
                  std::vector<uint8_t>& del) {
  del.assign(size_t(num), 0);
  if (c.is_interval_) {
    for (HighsInt i = std::max<HighsInt>(c.from_, 0);
         i <= c.to_ && i < num; ++i)
      del[size_t(i)] = 1;
  } else if (c.is_set_) {
    for (HighsInt k = 0; k < c.set_num_entries_; ++k) {
      const HighsInt i = c.set_[size_t(k)];
      if (i >= 0 && i < num) del[size_t(i)] = 1;
    }
  } else if (c.is_mask_) {
    for (HighsInt i = 0; i < num && i < HighsInt(c.mask_.size()); ++i)
      if (c.mask_[size_t(i)]) del[size_t(i)] = 1;
  }
}
}  // namespace beers_simplex_detail

// Routes and the object's index types coincide (LpIndex is HighsInt in
// this build), so index arrays pass without a copy.
static_assert(sizeof(LpIndex) == sizeof(HighsInt),
              "the routes read the object's index arrays in place");

namespace beers_simplex_detail {
// An index collection as the routes take an edit: a range, or a set in the
// caller's order (order, when the edit came as a set), or a mask's set.
template <typename Range, typename Set>
void forEdit(const HighsIndexCollection& c, HighsInt dim,
             const HighsInt* order, Range range, Set set) {
  if (c.is_interval_) {
    range(LpIndex(c.from_), LpIndex(c.to_));
  } else if (c.is_set_) {
    set(LpIndex(c.set_num_entries_),
        reinterpret_cast<const LpIndex*>(order ? order : c.set_.data()));
  } else if (c.is_mask_) {
    std::vector<LpIndex> list;
    for (HighsInt k = 0; k < HighsInt(c.mask_.size()); ++k)
      if (c.mask_[size_t(k)]) list.push_back(LpIndex(k));
    set(LpIndex(list.size()), list.data());
  } else {
    range(0, LpIndex(dim - 1));
  }
}
}  // namespace beers_simplex_detail

namespace beers_simplex_detail {
// The object's basis rules for its structural edits, on a basis of the
// dimensions before the edit
void rowsAdded(HighsBasis& b, const HighsInt num_new_row) {
  // New rows basic in a useful basis
  if (!b.useful) return;
  b.row_status.resize(b.row_status.size() + size_t(num_new_row),
                      HighsBasisStatus::kBasic);
}
void rowsDeleted(HighsBasis& b, const std::vector<uint8_t>& del) {
  // The entries go; deleting a nonbasic row invalidates the basis
  if (!b.useful || b.row_status.size() != del.size()) return;
  size_t next = 0;
  bool nonbasic = false;
  for (size_t i = 0; i < del.size(); ++i) {
    if (del[i]) {
      if (b.row_status[i] != HighsBasisStatus::kBasic) nonbasic = true;
      continue;
    }
    b.row_status[next++] = b.row_status[i];
  }
  b.row_status.resize(next);
  if (nonbasic) b.valid = false;
}
void colsAdded(HighsBasis& b, const HighsLp& lp, const HighsInt n0) {
  // New columns nonbasic at a bound (the object's rule)
  if (!b.useful) return;
  for (HighsInt j = n0; j < lp.num_col_; ++j) {
    const double lower = lp.col_lower_[size_t(j)];
    const double upper = lp.col_upper_[size_t(j)];
    HighsBasisStatus status = HighsBasisStatus::kZero;
    if (lower == upper)
      status = HighsBasisStatus::kLower;
    else if (!highs_isInfinity(-lower))
      status = !highs_isInfinity(upper) && std::fabs(lower) >= std::fabs(upper)
                   ? HighsBasisStatus::kUpper
                   : HighsBasisStatus::kLower;
    else if (!highs_isInfinity(upper))
      status = HighsBasisStatus::kUpper;
    b.col_status.push_back(status);
  }
}
void colsDeleted(HighsBasis& b, const std::vector<uint8_t>& del) {
  // The entries go; deleting a basic column invalidates the basis
  if (!b.useful || b.col_status.size() != del.size()) return;
  size_t next = 0;
  for (size_t j = 0; j < del.size(); ++j) {
    if (del[j]) {
      if (b.col_status[j] == HighsBasisStatus::kBasic) b.valid = false;
      continue;
    }
    b.col_status[next++] = b.col_status[j];
  }
  b.col_status.resize(next);
}
}  // namespace beers_simplex_detail

BeersSimplexRoutesHost::BeersSimplexRoutesHost(BeersSimplex& simplex)
    : s_(simplex) {}

BeersSimplexRoutesHost::~BeersSimplexRoutesHost() = default;

void BeersSimplexRoutesHost::beginEdit(const HighsInt rows, const HighsInt cols) {
  edit_rows_ = rows;
  edit_cols_ = cols;
  handed_in_edit_ = false;
}

template <class Rule>
void BeersSimplexRoutesHost::endEdit(Rule rule) {
  edit_rows_ = edit_cols_ = -1;
  // The store, kept apart while the routes hold the basis, takes the
  // object's rule for the edit
  if (routes_hold_basis_) rule(store_);
  if (!handed_in_edit_) return;
  handed_in_edit_ = false;
  // A basis the routes handed over during the edit (of the dimensions
  // before it): the same rule makes it the store's at the new dimensions
  HighsBasis edited;
  lp_iface_conversions::basisToObject(handed_, edited);
  edited.useful = true;
  rule(edited);
  LpBasis neutral;
  lp_iface_conversions::basisFromObject(edited, neutral);
  neutral.exact = handed_.exact;
  if (setStoreBasis(neutral) != LpReturn::kOk) {
    // As the object's rule left it: no valid basis
    if (routes_hold_basis_)
      store_.valid = false;
    else
      s_.basis_->valid = false;
  }
}
// ---- The object's edits ---------------------------------------------------------

void BeersSimplexRoutesHost::afterAddCols(const HighsLp& lp,
                                          const HighsSparseMatrix& new_cols) {
  if (!routes_) return;
  syncTolerances();
  const HighsInt k = new_cols.num_col_;
  const HighsInt n0 = lp.num_col_ - k;
  // The object applied its basis rule to its own basis; the store and a
  // basis the routes hand over take the same rule (endEdit)
  LpBasis carried;
  beginEdit(lp.num_row_, n0);
  const bool engine =
      routes_->beforeColAdd(true, LpIndex(lp.num_row_), LpIndex(n0), carried);
  endEdit([&lp, n0](HighsBasis& b) { beers_simplex_detail::colsAdded(b, lp, n0); });
  routes_->afterColAdd(engine, true, carried, LpIndex(k),
                       lp.col_lower_.data() + n0, lp.col_upper_.data() + n0);
  syncObject();
}

void BeersSimplexRoutesHost::afterAddRows(const HighsLp& lp,
                                          const HighsSparseMatrix& new_rows) {
  const HighsInt k = new_rows.num_row_;
  if (routes_) {
    syncTolerances();
    const HighsInt m0 = lp.num_row_ - k;
    beginEdit(m0, lp.num_col_);
    const bool engine =
        routes_->beforeRowAdd(true, LpIndex(m0), LpIndex(lp.num_col_));
    endEdit([k](HighsBasis& b) { beers_simplex_detail::rowsAdded(b, k); });
    // The routes take the rows as the caller gave them (unscaled,
    // row-wise); a scaled LP's rows are not theirs to append
    const bool ok = new_rows.isRowwise() && !lp.scale_.has_scaling;
    routes_->afterRowAdd(
        engine, ok, LpIndex(k), lp.row_lower_.data() + m0,
        lp.row_upper_.data() + m0, LpIndex(ok ? new_rows.start_[size_t(k)] : 0),
        reinterpret_cast<const LpIndex*>(new_rows.start_.data()),
        reinterpret_cast<const LpIndex*>(new_rows.index_.data()),
        new_rows.value_.data());
    syncObject();
  }
}

void BeersSimplexRoutesHost::afterDeleteCols(
    const HighsLp& lp, const HighsIndexCollection& deleted) {
  if (!routes_) return;
  syncTolerances();
  std::vector<uint8_t> del;
  beers_simplex_detail::deletionMask(deleted, deleted.dimension_, del);
  LpIndex count = 0;
  for (uint8_t d : del) count += d != 0;
  LpBasis carried;
  beginEdit(lp.num_row_, HighsInt(del.size()));
  const bool engine =
      routes_->beforeColDelete(LpIndex(lp.num_row_), del, carried);
  endEdit([&del](HighsBasis& b) { beers_simplex_detail::colsDeleted(b, del); });
  routes_->afterColDelete(engine, true, carried, count);
  syncObject();
}

void BeersSimplexRoutesHost::afterDeleteRows(
    const HighsLp& lp, const HighsIndexCollection& deleted) {
  if (!routes_) return;
  syncTolerances();
  std::vector<uint8_t> del;
  beers_simplex_detail::deletionMask(deleted, deleted.dimension_, del);
  beginEdit(deleted.dimension_, lp.num_col_);
  const bool engine = routes_->beforeRowDelete(LpIndex(deleted.dimension_),
                                               LpIndex(lp.num_col_), del);
  endEdit([&del](HighsBasis& b) { beers_simplex_detail::rowsDeleted(b, del); });
  routes_->afterRowDelete(engine, true);
  syncObject();
}

void BeersSimplexRoutesHost::afterChangeCoefficient(const HighsLp& lp,
                                                    const HighsInt row,
                                                    const HighsInt col) {
  if (!routes_) return;
  syncTolerances();
  if (routes_hold_basis_ && size_t(col) < store_.col_status.size() &&
      store_.col_status[size_t(col)] == HighsBasisStatus::kBasic) {
    store_.alien = true;
    store_.was_alien = true;
  }
  LpBasis carried;
  const bool engine = routes_->beforeCoefficient(
      row >= 0 && row < lp.num_row_ && col >= 0 && col < lp.num_col_,
      LpIndex(lp.num_row_), LpIndex(lp.num_col_), LpIndex(col), carried);
  routes_->afterCoefficient(engine, true, carried);
  syncObject();
}

void BeersSimplexRoutesHost::afterScale() {
  if (!routes_) return;
  keepRoutedAnswer();
  routes_->dropEngineState();
  syncObject();
}

void BeersSimplexRoutesHost::afterChangeCosts(
    const HighsLp& lp, const HighsIndexCollection& changed,
    const HighsInt* order) {
  if (!routes_) return;
  syncTolerances();
  beers_simplex_detail::forEdit(
      changed, lp.num_col_, order,
      [&](LpIndex from, LpIndex to) { routes_->noteCostEditRange(from, to); },
      [&](LpIndex num, const LpIndex* set) {
        routes_->noteCostEdits(num, set);
      });
  syncObject();
}

void BeersSimplexRoutesHost::afterChangeBounds(
    const HighsLp& lp, const HighsIndexCollection& changed,
    const HighsInt* order, const bool cols) {
  if (!routes_) return;
  syncTolerances();
  storeBoundEdit(changed, cols);
  beers_simplex_detail::forEdit(
      changed, cols ? lp.num_col_ : lp.num_row_, order,
      [&](LpIndex from, LpIndex to) {
        routes_->noteBoundEditRange(cols, from, to);
      },
      [&](LpIndex num, const LpIndex* set) {
        routes_->noteBoundEdits(cols, num, set);
      });
  syncObject();
}

void BeersSimplexRoutesHost::afterLpRewritten() {
  // The routes' states belong to the LP as it was (a sense or offset
  // change drops them, as any model change)
  if (routes_ && !keep_retained_) {
    keepRoutedAnswer();
    routes_->dropEngineState();
    syncObject();
  }
}

void BeersSimplexRoutesHost::afterNewBasis() {
  if (!routes_ || keep_retained_ || store_writes_void_) return;
  // A basis set from outside without an offer first (a caller of the
  // plain setBasis): offered now, the object's own basis kept as the store
  // if the routes take it
  if (!basis_offered_) {
    syncTolerances();
    store_writes_void_ = true;
    offerBasisToRoutes(*s_.basis_);
    store_writes_void_ = false;
  }
  basis_offered_ = false;
  syncObject();
}

bool BeersSimplexRoutesHost::offerForFactor(const HighsBasis& basis,
                                            const bool only_from_known_basis) {
  // An alien basis set from outside: the routes are offered it first; a
  // pending engine of theirs repairs it at its next solve
  if (routes_ && !only_from_known_basis && !keep_retained_ &&
      !store_writes_void_) {
    bool taken = false;
    if (basis_offered_) {
      taken = basis_taken_;
    } else {
      syncTolerances();
      store_writes_void_ = true;
      taken = offerBasisToRoutes(basis);
      store_writes_void_ = false;
      basis_taken_ = taken;
    }
    return taken;
  }
  return false;
}

void BeersSimplexRoutesHost::keepRoutedAnswer() {
  // The routes' vectors of the last answer become the object's before the
  // routes drop their states, so a reader after the drop sees what it
  // would see with the built-in: the answer, valid as it was
  if (!routes_) return;
  const uint8_t parts = uint8_t(
      routes_pending_ & *s_.pending_ &
      (kBeersSimplexPartPrimal | kBeersSimplexPartDual));
  if (!parts) return;
  s_.exportParts(parts, *s_.solution_, *s_.basis_);
  *s_.pending_ &= static_cast<uint8_t>(~parts);
}
// ---- Solves and the services of the live state --------------------------------

void BeersSimplexRoutesHost::handOverLive() {
  if (routes_ && routes_->hasLive()) {
    routes_->abandonLive();
    syncObject();
  }
}

uint8_t BeersSimplexRoutesHost::exportRouted(uint8_t parts,
                                             HighsSolution& solution,
                                             HighsBasis& basis) {
  // The parts the routes answer: their current state's
  const uint8_t routed = routes_ ? uint8_t(parts & routes_pending_) : 0;
  if (routed) {
    const std::vector<double>* v;
    if (routed & kBeersSimplexPartPrimal) {
      if ((v = routes_->vector(0))) solution.col_value = *v;
      if ((v = routes_->vector(2))) solution.row_value = *v;
    }
    if (routed & kBeersSimplexPartDual) {
      if ((v = routes_->vector(1))) solution.col_dual = *v;
      if ((v = routes_->vector(3))) solution.row_dual = *v;
    }
    if ((routed & kBeersSimplexPartBasis) && routes_->holdsBasis()) {
      LpBasis& held = exported_;
      routes_->exportBasis(held);
      lp_iface_conversions::basisStatusesToObject(held, basis);
    }
    routes_pending_ &= static_cast<uint8_t>(~routed);
    parts &= static_cast<uint8_t>(~routed);
  }
  return parts;
}

const HighsInt* BeersSimplexRoutesHost::basicIndex() const {
  return reinterpret_cast<const HighsInt*>(routes_->basicHeader());
}

bool BeersSimplexRoutesHost::isNonbasic(const HighsInt var) const {
  const HighsInt n = s_.lp_->num_col_;
  return (var < n ? routes_->colBasisStatus(LpIndex(var))
                  : routes_->rowBasisStatus(LpIndex(var - n))) !=
         LpBasisStatus::kBasic;
}

void BeersSimplexRoutesHost::basisInverseRow(const HighsInt row,
                                             const double value,
                                             HVector& row_ep) {
  // The live state's row of B^-1, in the object's convention (a member
  // scratch: its dense array is set up once per dimension)
  LpSparseVector& out = inverse_row_scratch_;
  LpReturn status = LpReturn::kOk;
  routes_->basisInverseRow(LpIndex(row), out, status);
  if (status != LpReturn::kOk) return;
  for (LpIndex k = 0; k < out.count; ++k) {
    const LpIndex i = out.index[size_t(k)];
    row_ep.array[size_t(i)] = value * out.array[size_t(i)];
    row_ep.index[size_t(row_ep.count++)] = HighsInt(i);
  }
}

bool BeersSimplexRoutesHost::readRouteRay(HighsRayRecord& dual_ray) {
  // The routes' answer: their Farkas multipliers w (the object's dual ray
  // is -w), read now; the record only marks that there is one
  if (routes_) {
    bool has_ray = false;
    if (routes_->getFarkasRay(has_ray, route_ray_)) {
      dual_ray.clear();
      if (has_ray) {
        dual_ray.index = 0;
        dual_ray.sign = 1;
      }
      route_ray_held_ = has_ray;
      return true;
    }
  }
  route_ray_held_ = false;
  return false;
}

void BeersSimplexRoutesHost::dualRaySparse(HVector& row_ep) const {
  // In the order the engine listed the multipliers
  for (LpIndex k = 0; k < route_ray_.count; ++k) {
    const LpIndex i = route_ray_.index[size_t(k)];
    row_ep.array[size_t(i)] = -route_ray_.array[size_t(i)];
    row_ep.index[size_t(row_ep.count++)] = HighsInt(i);
  }
}

double BeersSimplexRoutesHost::basisCondition(const HighsLp& lp) const {
  const HighsInt num_col = lp.num_col_, num_row = lp.num_row_;
  if (num_row == 0) return 1;
  const LpIndex* head = routes_->basicHeader();
  if (!head) return kHighsInf;
  // ||B||_1 of the object's basis matrix (logical columns +e_i)
  const double norm_b = lp_engine_conventions::basisMatrixNorm1(
      head, int(num_row), int(num_col), lp.a_matrix_.start_.data(),
      lp.a_matrix_.value_.data());
  // ||B^-1||_1: the largest column sum, accumulated over the rows
  return lp_engine_conventions::conditionByInverseRows(
      norm_b, int(num_row), [this](const int r, double* row) {
        LpReturn status = LpReturn::kOk;
        return routes_->basisInverseRowDense(LpIndex(r), row, status) &&
               status == LpReturn::kOk;
      });
}

bool BeersSimplexRoutesHost::saveIterate() {
  // The routes keep their live state as the saved one
  if (routes_) {
    syncTolerances();
    if (routes_->saveIterate()) return true;
  }
  return false;
}

bool BeersSimplexRoutesHost::restoreIterate() {
  if (routes_) {
    syncTolerances();
    const bool restored = routes_->restoreIterate();
    syncObject();
    // The saved state is live again: the object's basis is its (pending)
    if (restored) return true;
  }
  return false;
}

const HighsBasis& BeersSimplexRoutesHost::storeBasis() const {
  return routes_hold_basis_ ? store_ : *s_.basis_;
}

// The presolve component of the cold route's reduction (reduceModel), with
// the options and the clock it ran with.
struct BeersSimplexRoutesHost::Reduction {
  PresolveComponent component;
  HighsOptions options;
  HighsTimer timer;
};

// The routes' host: the object's incumbent LP (views without copies), its
// options, the basis store (storeBasis), the LP presolve as a service and
// the caller's work clock.
class BeersSimplexRoutesHost::Host final : public BeersLpRouteHost {
 public:
  explicit Host(BeersSimplexRoutesHost& routes) : s_(routes) {}

  LpIndex numCols() const override { return LpIndex(lp().num_col_); }
  LpIndex numRows() const override { return LpIndex(lp().num_row_); }
  LpSense objectiveSense() const override {
    return lp_iface_conversions::lpSense(lp().sense_);
  }
  LpCount numNonzeros() const override {
    return LpCount(lp().a_matrix_.numNz());
  }
  const double* colCostData() const override { return lp().col_cost_.data(); }
  const double* colLowerData() const override {
    return lp().col_lower_.data();
  }
  const double* colUpperData() const override {
    return lp().col_upper_.data();
  }
  const double* rowLowerData() const override {
    return lp().row_lower_.data();
  }
  const double* rowUpperData() const override {
    return lp().row_upper_.data();
  }
  LpReturn getModel(LpModel& model) const override {
    lp_iface_conversions::lpModelOf(lp(), model);
    return LpReturn::kOk;
  }
  LpSolveDefaults solveDefaults() const override {
    const HighsOptions& options = *s_.s_.options_;
    LpSolveDefaults defaults;
    defaults.primal_feasibility_tolerance =
        options.primal_feasibility_tolerance;
    defaults.dual_feasibility_tolerance = options.dual_feasibility_tolerance;
    defaults.iteration_limit =
        options.simplex_iteration_limit >= kHighsIInf
            ? kLpCountInf
            : static_cast<LpCount>(options.simplex_iteration_limit);
    defaults.time_limit = options.time_limit;
    defaults.small_matrix_value = options.small_matrix_value;
    defaults.presolve =
        options.presolve == kHighsOffString ? LpToggle::kOff : LpToggle::kOn;
    defaults.random_seed = static_cast<int>(options.random_seed);
    return defaults;
  }
  LpMethod resolvedMethod(LpMethod method) const override {
    const HighsOptions& options = *s_.s_.options_;
    // The option that overrides any method choice (centring), then the
    // request's, then the one solver / simplex_strategy select.
    if (options.run_centring) return LpMethod::kBarrier;
    if (method != LpMethod::kDefault) return method;
    const std::string& solver = options.solver;
    if (solver == kSimplexString || solver == kHighsChooseString)
      return options.simplex_strategy == kSimplexStrategyPrimal
                 ? LpMethod::kPrimalSimplex
                 : LpMethod::kDualSimplex;
    if (solver == kIpmString || solver == kIpxString)
      return LpMethod::kBarrier;
    return LpMethod::kDefault;
  }
  // What the routes leave to the object, exactly the composite's rule:
  // the caller's callback must see the iterations, or the LP has a
  // crossed bound.  Whether the object may skip its skeleton is another
  // question (directSimplexPathAdmissible, asked by hostSolve).  The
  // skeleton duties a routed answer does without are none of the
  // answer's contract: log lines (output on), the clear of a solve
  // without warm start (the routes choose their own starts), the
  // debug-level assessment, and the thread-count check of run(); an LP
  // with an infinite cost is refused by the engine's load, so the route
  // does not take it and the skeleton (handleInfCost) solves it.
  bool nativeSolveRequired() const override {
    return s_.s_.highs_->simplexCrossedBounds() || s_.callback_required_;
  }
  int nativeStatusCode(LpStatus status) const override {
    return lp_iface_conversions::nativeStatusCodeOfRoute(status);
  }
  // The payload kind of the object's own bases, as the adapter's.
  BeersLpSource kind() const override { return BeersLpSource::kDefault; }
  bool basisValid() const override { return s_.storeBasis().valid; }
  LpReturn getBasis(LpBasis& basis) const override {
    lp_iface_conversions::basisFromObject(s_.storeBasis(), basis);
    return LpReturn::kOk;
  }
  LpReturn setBasis(const LpBasis& basis) override {
    return s_.setStoreBasis(basis);
  }
  bool reducesModels() const override { return true; }
  LpReturn reduceModel(double time_limit, LpReduction& reduction) override;
  LpReturn expandReduced(const LpBasis& reduced_basis,
                         const std::vector<double>& col_value_reduced,
                         const std::vector<double>& col_dual_reduced,
                         const std::vector<double>& row_dual_reduced,
                         LpBasis& basis,
                         std::vector<double>& col_value) override;
  void releaseReduction() override { s_.reduction_.reset(); }
  void clearSolverState() override {
    // The object's solver state and basis go; the routes dropped theirs
    // already (BeersLpRoutes::solve)
    s_.keep_retained_ = true;
    s_.s_.highs_->clearSolver();
    s_.keep_retained_ = false;
    // The store is the object's cleared basis; nothing is pending
    s_.routes_hold_basis_ = false;
    s_.routes_pending_ = 0;
  }
  double effort() const override {
    const BeersSimplexRequest* r = s_.request_;
    if (r && r->work_clock) return r->work_clock(r->work_clock_data);
    return s_.s_.cumulativeSyntheticTick();
  }
  void chargeEngine(double effort) override { s_.route_ticks_ += effort; }

 private:
  const HighsLp& lp() const { return *s_.s_.lp_; }
  BeersSimplexRoutesHost& s_;
};

// The per-row and per-column term of a presolve run's work
// (Highs::runPresolve), as the adapter books its reductions.
static const double kBeersReductionWorkPerRowCol = 4.0;

LpReturn BeersSimplexRoutesHost::Host::reduceModel(double time_limit,
                                         LpReduction& reduction) {
  reduction = LpReduction();
  reduction.decided = LpStatus::kError;
  s_.reduction_.reset();
  const HighsLp& lp = this->lp();
  bool integral = false;
  for (const HighsVarType t : lp.integrality_)
    if (t != HighsVarType::kContinuous) integral = true;
  // An LP whose rows have no nonzeros is not reduced: presolve expects a
  // matrix with entries when the LP has rows (the solver object's own run
  // never presolves such an LP), and the engine solves it directly.
  if (lp.num_col_ <= 0 || lp.num_row_ <= 0 || !lp.a_matrix_.isColwise() ||
      lp.a_matrix_.numNz() == 0 || integral ||
      s_.s_.highs_->simplexCrossedBounds() ||
      s_.s_.highs_->getModel().needsMods(s_.s_.options_->infinite_cost))
    return LpReturn::kError;
  if (time_limit <= 0) {
    reduction.decided = LpStatus::kTimeLimit;
    return LpReturn::kOk;
  }
  std::unique_ptr<Reduction> r(new Reduction);
  // The options of a solve with LP presolve on; the time limit counts on
  // the component's own clock.
  r->options = *s_.s_.options_;
  r->options.presolve = kHighsOnString;
  r->options.output_flag = false;
  r->options.time_limit = time_limit < kLpInf ? time_limit : kHighsInf;
  r->timer.start();
  r->component.init(lp, r->timer);
  r->component.options_ = &r->options;
  const HighsPresolveStatus status = r->component.run();
  // The reduction's work goes to the object's presolve work, which the
  // clocks that count presolve work read (as for the object's own
  // presolve); the routes charge none of it themselves.
  // Reported in the caller's effort units (the clock's increase), booked
  const double effort_before = effort();
  *s_.s_.presolve_work_ +=
      double(lp.a_matrix_.numNz()) +
      kBeersReductionWorkPerRowCol * double(lp.num_row_ + lp.num_col_) +
      r->component.matrix_edits;
  reduction.work = effort() - effort_before;
  reduction.booked = true;
  switch (status) {
    case HighsPresolveStatus::kInfeasible:
      reduction.decided = LpStatus::kInfeasible;
      return LpReturn::kOk;
    case HighsPresolveStatus::kUnboundedOrInfeasible:
      reduction.decided = LpStatus::kUnboundedOrInfeasible;
      return LpReturn::kOk;
    case HighsPresolveStatus::kTimeout:
      reduction.decided = LpStatus::kTimeLimit;
      return LpReturn::kOk;
    case HighsPresolveStatus::kNotReduced:
    case HighsPresolveStatus::kReduced:
    case HighsPresolveStatus::kReducedToEmpty:
      break;
    default:
      return LpReturn::kError;
  }
  HighsLp& reduced = r->component.getReducedProblem();
  if (status == HighsPresolveStatus::kReducedToEmpty) {
    reduced.clear();
    reduced.offset_ = 0;
  }
  // As Highs::runPresolve leaves it: no scaling, no integrality vector.
  reduced.clearScale();
  reduced.integrality_.clear();
  reduced.setMatrixDimensions();
  reduced.ensureColwise();
  // The reduced LP is a minimisation (presolve negates a maximisation's
  // costs and offset).
  if (reduced.sense_ != ObjSense::kMinimize) return LpReturn::kError;
  lp_iface_conversions::lpModelOf(reduced, reduction.model);
  reduction.changed = status != HighsPresolveStatus::kNotReduced;
  reduction.decided = LpStatus::kNotSolved;
  s_.reduction_ = std::move(r);
  return LpReturn::kOk;
}

LpReturn BeersSimplexRoutesHost::Host::expandReduced(
    const LpBasis& reduced_basis, const std::vector<double>& col_value_reduced,
    const std::vector<double>& col_dual_reduced,
    const std::vector<double>& row_dual_reduced, LpBasis& basis,
    std::vector<double>& col_value) {
  basis.clear();
  col_value.clear();
  if (!s_.reduction_) return LpReturn::kError;
  PresolveComponentData& data = s_.reduction_->component.data_;
  const HighsLp& reduced = data.reduced_lp_;
  const HighsLp& lp = this->lp();
  const size_t num_col = size_t(reduced.num_col_);
  const size_t num_row = size_t(reduced.num_row_);
  if (col_value_reduced.size() != num_col ||
      col_dual_reduced.size() != num_col ||
      row_dual_reduced.size() != num_row || !reduced_basis.valid ||
      reduced_basis.col_status.size() != num_col ||
      reduced_basis.row_status.size() != num_row)
    return LpReturn::kError;
  HighsSolution& solution = data.recovered_solution_;
  solution.clear();
  solution.col_value = col_value_reduced;
  solution.col_dual = col_dual_reduced;
  solution.row_dual = row_dual_reduced;
  // The postsolve stack recomputes the activities it needs.
  solution.row_value.assign(num_row, 0.0);
  solution.value_valid = true;
  solution.dual_valid = true;
  HighsBasis& native = data.recovered_basis_;
  lp_iface_conversions::basisToObject(reduced_basis, native);
  native.valid = true;
  native.alien = false;
  native.was_alien = false;
  native.useful = true;
  if (!isBasisConsistent(reduced, native)) return LpReturn::kError;
  data.postSolveStack.undo(s_.reduction_->options, solution, native);
  if (solution.col_value.size() != size_t(lp.num_col_) ||
      native.col_status.size() != size_t(lp.num_col_) ||
      native.row_status.size() != size_t(lp.num_row_) || !native.valid)
    return LpReturn::kError;
  calculateRowValuesQuad(lp, solution);
  // Postsolve tells basic from nonbasic only; the bound of a nonbasic
  // variable follows from the point.
  refineBasis(lp, solution, native);
  lp_iface_conversions::basisFromObject(native, basis);
  basis.valid = true;
  basis.exact = isBasisConsistent(lp, native);
  col_value = solution.col_value;
  return LpReturn::kOk;
}
void BeersSimplexRoutesHost::setClass(const BeersSimplexClass& cls) {
  const bool states = (cls.lanes & kBeersSimplexLaneStates) != 0;
  if (!states) {
    if (routes_ && routes_->nodeLpEnabled()) {
      routes_->enableNodeLp(false);
      syncObject();
    }
    return;
  }
  if (!routes_) {
    host_.reset(new Host(*this));
    routes_.reset(new BeersLpRoutes(*host_));
    seen_primal_tolerance_ = s_.options_->primal_feasibility_tolerance;
    seen_dual_tolerance_ = s_.options_->dual_feasibility_tolerance;
  } else if (!routes_->nodeLpEnabled()) {
    routes_->enableNodeLp(true);
    routes_->enableCleanup(true);
  }
  const bool cleanup = (cls.lanes & kBeersSimplexLaneCleanup) != 0;
  if (cleanup != routes_->cleanupEnabled()) routes_->enableCleanup(cleanup);
  if (cls.class_id >= 0) routes_->setAuxiliaryClass(LpRouteClass(cls.class_id));
  routes_->setReportLevel(cls.nesting_level);
}

bool BeersSimplexRoutesHost::takesHints(const uint32_t hints) const {
  return routes_ && routes_->routesHints(hints);
}

void BeersSimplexRoutesHost::syncTolerances() {
  if (!routes_) return;
  const double primal = s_.options_->primal_feasibility_tolerance;
  const double dual = s_.options_->dual_feasibility_tolerance;
  if (primal == seen_primal_tolerance_ && dual == seen_dual_tolerance_)
    return;
  routes_->noteTolerances(seen_primal_tolerance_, primal, seen_dual_tolerance_,
                          dual);
  seen_primal_tolerance_ = primal;
  seen_dual_tolerance_ = dual;
}
// ---- The object's parts and the routes' state -------------------------------

void BeersSimplexRoutesHost::syncObject() {
  if (!routes_) return;
  // Parts the object exported or dropped meanwhile are its own
  routes_pending_ &= *s_.pending_;
  const bool hold = routes_->holdsBasis();
  if (hold) {
    if (!routes_hold_basis_) {
      // The object's basis is the host's store until now: kept apart
      if (*s_.pending_ & kBeersSimplexPartBasis) {
        s_.exportParts(kBeersSimplexPartBasis, *s_.solution_, *s_.basis_);
        *s_.pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
      }
      store_ = *s_.basis_;
      routes_hold_basis_ = true;
    }
    // While held, the object's copy only needs the LP's dimensions (the
    // object's edits apply to it; its content is exported before a read)
    s_.basis_->col_status.resize(size_t(s_.lp_->num_col_), HighsBasisStatus::kLower);
    s_.basis_->row_status.resize(size_t(s_.lp_->num_row_), HighsBasisStatus::kBasic);
    s_.basis_->valid = true;
    s_.basis_->alien = false;
    s_.basis_->useful = true;
    s_.basis_->was_alien = false;
    // (compared first: syncObject follows every hook and answer)
    static const std::string kRoutesOrigin = "Beers LP routes";
    if (s_.basis_->debug_origin_name != kRoutesOrigin)
      s_.basis_->debug_origin_name = kRoutesOrigin;
    routes_pending_ |= kBeersSimplexPartBasis;
  } else if (routes_hold_basis_) {
    // The routes let go: the host's store is the object's basis again
    routes_pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    *s_.pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    *s_.basis_ = store_;
    routes_hold_basis_ = false;
  }
  // (read after the basis: its export above may run the routes' code)
  BeersLpRoutes::AnswerFlags flags;
  routes_->answerFlags(flags);
  const struct {
    uint8_t part;
    int a, b;
  } vectors[2] = {{kBeersSimplexPartPrimal, 0, 2},
                  {kBeersSimplexPartDual, 1, 3}};
  for (const auto& v : vectors) {
    if (flags.holds_vector[v.a] || flags.holds_vector[v.b]) {
      routes_pending_ |= v.part;
    } else if (routes_pending_ & v.part) {
      // The routes let go of an answer the object never received (a drop
      // the object did not announce first, keepRoutedAnswer): its own
      // vectors are older, so they read as no solution, as after an edit
      // (at the LP's dimensions: they stayed as they were across the
      // edits the routes followed)
      routes_pending_ &= static_cast<uint8_t>(~v.part);
      *s_.pending_ &= static_cast<uint8_t>(~v.part);
      if (v.part == kBeersSimplexPartPrimal)
        s_.solution_->value_valid = false;
      else
        s_.solution_->dual_valid = false;
      *s_.model_status_ = HighsModelStatus::kNotset;
      std::vector<double>& col =
          v.part == kBeersSimplexPartPrimal ? s_.solution_->col_value
                                            : s_.solution_->col_dual;
      std::vector<double>& row =
          v.part == kBeersSimplexPartPrimal ? s_.solution_->row_value
                                            : s_.solution_->row_dual;
      col.resize(size_t(s_.lp_->num_col_), 0.0);
      row.resize(size_t(s_.lp_->num_row_), 0.0);
    }
  }
  if (flags.primal_answered) s_.solution_->value_valid = flags.primal_valid;
  if (flags.dual_answered) s_.solution_->dual_valid = flags.dual_valid;
  // The routes' answer is no longer current: the object's solve state
  // reads as after an edit
  if (flags.stale) *s_.model_status_ = HighsModelStatus::kNotset;
  // Written last (exportParts may run inside a callback meanwhile)
  *s_.pending_ |= routes_pending_;
}

LpReturn BeersSimplexRoutesHost::setStoreBasis(const LpBasis& basis) {
  // Superseded by the object's own write (a basis set from outside)
  if (store_writes_void_) return LpReturn::kOk;
  const HighsLp& lp = *s_.lp_;
  // During an edit hook (the object has already edited its LP) a basis of
  // the dimensions before the edit waits for the edit's rule (endEdit)
  if (edit_rows_ >= 0 && basis.valid &&
      basis.col_status.size() == size_t(edit_cols_) &&
      basis.row_status.size() == size_t(edit_rows_) &&
      (edit_rows_ != lp.num_row_ || edit_cols_ != lp.num_col_)) {
    handed_ = basis;
    handed_in_edit_ = true;
    return LpReturn::kOk;
  }
  if (!basis.valid || basis.col_status.size() != size_t(lp.num_col_) ||
      basis.row_status.size() != size_t(lp.num_row_))
    return LpReturn::kError;
  HighsBasis install;
  lp_iface_conversions::basisToObject(basis, install);
  if (install.alien) {
    // As the object installs an alien basis: completed and repaired by
    // the engine's factor
    install.was_alien = true;
    if (s_.engine_.installBasis(lp, *s_.options_, install) != HighsStatus::kOk)
      return LpReturn::kError;
  } else if (!isBasisConsistent(lp, install)) {
    return LpReturn::kError;
  }
  install.valid = true;
  install.useful = true;
  install.alien = false;
  install.debug_origin_name = "Beers LP store";
  // What the object's onNewBasis tells this implementation
  s_.engine_.newBasis();
  s_.clearRayRecords();
  if (routes_hold_basis_) {
    store_ = std::move(install);
  } else {
    // The object's basis is the store: a pending basis is replaced
    if (*s_.pending_ & kBeersSimplexPartBasis)
      *s_.pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    *s_.basis_ = std::move(install);
  }
  return LpReturn::kOk;
}

void BeersSimplexRoutesHost::storeBoundEdit(const HighsIndexCollection& changed,
                                            const bool cols) {
  if (!routes_hold_basis_ || !store_.valid) return;
  beers_simplex_detail::nonbasicStatusRule(*s_.lp_, changed, cols, store_);
}
// ---- Solves -------------------------------------------------------------------

void BeersSimplexRoutesHost::writeRouteAnswer(const BeersLpRoutes::Outcome outcome,
                                              const LpSolveResult& result,
                                              BeersSimplexResolveState& state) {
  HighsInfo& info = state.info;
  info.invalidate();
  state.model_status = lp_iface_conversions::modelStatusOfRoute(result.status);
  info.objective_function_value = result.objective;
  info.simplex_iteration_count =
      HighsInt(std::max<LpCount>(0, result.simplex_iterations));
  info.ipm_iteration_count = HighsInt(std::max<LpCount>(0, result.ipm_iterations));
  info.crossover_iteration_count =
      HighsInt(std::max<LpCount>(0, result.crossover_iterations));
  info.primal_solution_status = HighsInt(result.primal_status);
  info.dual_solution_status = HighsInt(result.dual_status);
  info.basis_validity =
      result.basis_valid ? kBasisValidityValid : kBasisValidityInvalid;
  info.max_primal_infeasibility = result.max_primal_infeasibility;
  info.max_dual_infeasibility = result.max_dual_infeasibility;
  info.valid = true;
  s_.note_.path = outcome == BeersLpRoutes::Outcome::kAnswered
                   ? BeersSimplexAnswerNote::kOwn
                   : BeersSimplexAnswerNote::kUnanswered;
  s_.note_.work_stop = result.status == LpStatus::kWorkLimit;
  s_.note_.max_step_work = result.max_step_work;
  syncObject();
  state.answered_directly = true;
}

HighsStatus BeersSimplexRoutesHost::resolve(BeersSimplexResolveState& state,
                                            const BeersSimplexRequest& request) {
  syncTolerances();
  s_.clearRayRecords();
  const BeersSimplexRequest& caller = state.caller_request;
  LpSolveRequest routed;
  routed.start = caller.start == BeersSimplexStart::kCold ? LpStart::kCold
                                                          : LpStart::kWarm;
  routed.method = caller.method == BeersSimplexMethod::kDual
                      ? LpMethod::kDualSimplex
                  : caller.method == BeersSimplexMethod::kPrimal
                      ? LpMethod::kPrimalSimplex
                      : LpMethod::kDefault;
  routed.presolve = caller.presolve == BeersSimplexToggle::kOn ? LpToggle::kOn
                    : caller.presolve == BeersSimplexToggle::kOff
                        ? LpToggle::kOff
                        : LpToggle::kDefault;
  routed.time_limit = caller.time_limit;
  routed.iteration_limit =
      caller.iteration_limit == BeersSimplexRequest::kNoIterationLimit
          ? kLpCountInf
          : LpCount(caller.iteration_limit);
  routed.objective_cutoff = caller.objective_cutoff;
  routed.interrupt = caller.interrupt;
  routed.hints = caller.hints;
  // A work stop marks the request work-limited; the stop itself is on the
  // caller's clock (Host::effort)
  if (caller.work_stop < kHighsInf) routed.work_deadline = caller.work_stop;
  struct Scope {
    BeersSimplexRoutesHost& s;
    ~Scope() { s.request_ = nullptr; }
  } scope{*this};
  request_ = &caller;
  // (kept after the call: the routes' queries between solves read it, as
  // the composite read its callback chain)
  callback_required_ = caller.callback_required;
  BeersLpRoutes::HostSolve host_solve;
  LpSolveResult result;
  // The object's run clock runs while the routes work when the request's
  // options were set up before the call (by the caller, or by the object
  // for a request whose hints the routes do not take): its time_limit
  // option is the run time at that set-up plus the time left, so a solve
  // the routes leave must see the routes' wall on that clock. A deferred
  // set-up takes the routes' wall off the time left itself (the caller's
  // set-up call), so the hot path reads no clock here.
  const bool timer_started =
      state.set_up_before_call && !state.timer.running();
  if (timer_started) state.timer.start();
  const BeersLpRoutes::Outcome outcome =
      routes_->solve(routed, caller.work_stop, result, host_solve);
  if (outcome != BeersLpRoutes::Outcome::kNotTaken) {
    ++s_.counts_.routed;
    writeRouteAnswer(outcome, result, state);
    if (outcome != BeersLpRoutes::Outcome::kAnswered)
      return HighsStatus::kWarning;
    // (the object's bookkeeping may have marked the answer stale)
    return state.model_status ==
                   lp_iface_conversions::modelStatusOfRoute(result.status)
               ? lp_iface_conversions::callStatusOfRoute(result.status)
               : highsStatusFromHighsModelStatus(state.model_status);
  }
  if (timer_started) state.timer.stop();
  // Not the routes': they let go of their state (abandon), so the object's
  // basis is the store again, and the object's own solve answers.
  syncObject();
  ++s_.counts_.route_passes;
  return hostSolve(state, request, host_solve);
}

HighsStatus BeersSimplexRoutesHost::hostSolve(BeersSimplexResolveState& state,
                                              const BeersSimplexRequest& request,
                                              const BeersLpRoutes::HostSolve& host_solve) {
  const auto start = std::chrono::steady_clock::now();
  // The caller's set-up of the options this solve reads, undone on every
  // exit
  struct SetUpScope {
    const BeersSimplexRequest& caller;
    bool begun;
    explicit SetUpScope(const BeersSimplexRequest& r) : caller(r), begun(false) {}
    ~SetUpScope() {
      if (begun) caller.set_up(caller.set_up_data, false);
    }
  } set_up(state.caller_request);
  if (state.caller_request.set_up) {
    if (!state.caller_request.set_up(state.caller_request.set_up_data, true)) {
      routes_->afterHostSolve(host_solve, LpSolveResult(), 0.0);
      syncObject();
      return HighsStatus::kError;
    }
    set_up.begun = true;
  }
  // A cold start: the object's solver state goes, the routes keep theirs
  if (state.caller_request.start == BeersSimplexStart::kCold) {
    keep_retained_ = true;
    state.highs.clearSolver();
    keep_retained_ = false;
  }
  HighsStatus status;
  // (the object made no path decision for a request whose hints the
  // routes take; directSimplexPathAdmissible implies the own path's)
  if (state.highs.directSimplexPathAdmissible(request.entry)) {
    // The wall the routes spent comes off the request's time limit (the
    // skeleton's limit is the option the caller's set-up wrote: before the
    // call, on the run clock that ran during the routes (resolve), or
    // now, from the time left after the routes)
    BeersSimplexRequest left = request;
    if (left.time_limit < kHighsInf) {
      LpSolveRequest routed;
      routed.time_limit = left.time_limit;
      left.time_limit = BeersLpRoutes::hostTimeLimit(routed, host_solve);
    }
    status = s_.engine_.directResolve(state, left);
  } else {
    ++s_.counts_.skeleton;
    status = request.entry == BeersSimplexEntry::kRun ? state.highs.run()
                                                      : state.highs.optimizeLp();
  }
  const double seconds = std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - start)
                             .count();
  LpSolveResult result;
  result.simplex_iterations =
      status == HighsStatus::kError ? -1 : state.info.simplex_iteration_count;
  routes_->afterHostSolve(host_solve, result, seconds);
  syncObject();
  return status;
}
std::vector<double>* BeersSimplexRoutesHost::mutableAnswerVector(const int which) {
  // The routes' live vector itself (copy before mutate on a shared state),
  // as the readers of answerVector hold it
  const uint8_t part = which == 0 || which == 2 ? kBeersSimplexPartPrimal
                                                : kBeersSimplexPartDual;
  if (!routes_ || !(routes_pending_ & part) || (which != 0 && which != 1))
    return nullptr;
  return routes_->mutableVector(which);
}

bool BeersSimplexRoutesHost::answerObjective(double& value) const {
  return routes_ && routes_->objectiveValue(value);
}

bool BeersSimplexRoutesHost::basisTag(BeersSimplexStartTag& tag, bool& held) {
  if (!routes_) return false;
  BeersLpSource kind = BeersLpSource::kNone;
  int64_t tags[2] = {-1, -1};
  if (routes_->heldBasisTag(kind, tags)) {
    held = true;
  } else {
    // The store: the routes' tag while it is the basis they handed over
    LpBasis basis;
    lp_iface_conversions::basisFromObject(*s_.basis_, basis);
    routes_->restampHanded(basis);
    kind = basis.payload_source;
    tags[0] = basis.payload_tags[0];
    tags[1] = basis.payload_tags[1];
  }
  tag.kind = int32_t(kind);
  tag.tags[0] = tags[0];
  tag.tags[1] = tags[1];
  return held || kind != BeersLpSource::kNone;
}

void BeersSimplexRoutesHost::beginBasisOffer(const BeersSimplexStartTag& tag,
                                             const HighsBasis& basis) {
  offered_tag_ = tag;
  basis_offered_ = false;
  basis_taken_ = false;
  if (!routes_ || keep_retained_) return;
  syncTolerances();
  // Offered before the object checks and installs it: what the routes
  // hand over meanwhile (an abandoned state) goes to the store, which the
  // object's install then replaces, or keeps when it refuses the basis
  basis_taken_ = offerBasisToRoutes(basis);
}

void BeersSimplexRoutesHost::endBasisOffer() {
  offered_tag_ = BeersSimplexStartTag();
  basis_offered_ = false;
  basis_taken_ = false;
  if (routes_) syncObject();
}

bool BeersSimplexRoutesHost::readOwnBasis(LpBasis& basis, const bool handed_out) {
  // Only where the object would export the routes' basis: its basis is
  // pending with the routes, which still hold one
  if (!routes_ || !routes_hold_basis_ ||
      !(routes_pending_ & kBeersSimplexPartBasis) || !routes_->holdsBasis())
    return false;
  // The statuses the export writes, the tag basisTag gives (the live state
  // remembered as handed out), and the object's flags of a held basis
  if (handed_out)
    routes_->getBasis(basis);
  else
    routes_->exportBasis(basis);
  basis.valid = true;
  basis.exact = true;
  if (basis.payload_source == BeersLpSource::kNone) {
    basis.payload_values.clear();
    basis.payload_tags[0] = basis.payload_tags[1] = -1;
  }
  return true;
}

bool BeersSimplexRoutesHost::ownBasisStatus(const HighsInt var,
                                            HighsBasisStatus& status) const {
  // Where the export would write the live node state's statuses
  if (!routes_ || !routes_hold_basis_ ||
      !(routes_pending_ & kBeersSimplexPartBasis) || !routes_->liveHoldsBasis())
    return false;
  const HighsInt num_col = s_.lp_->num_col_;
  status = lp_iface_conversions::highsBasisStatus(
      var < num_col ? routes_->colBasisStatus(var)
                    : routes_->rowBasisStatus(var - num_col));
  return true;
}

bool BeersSimplexRoutesHost::ownBasisBasic(const HighsInt var, bool& basic) const {
  // Where ownBasisStatus reads the live node state's statuses
  if (!routes_ || !routes_hold_basis_ ||
      !(routes_pending_ & kBeersSimplexPartBasis) || !routes_->liveHoldsBasis())
    return false;
  const HighsInt num_col = s_.lp_->num_col_;
  basic = var < num_col ? routes_->colIsBasic(LpIndex(var))
                        : routes_->rowIsBasic(LpIndex(var - num_col));
  return true;
}

bool BeersSimplexRoutesHost::beginOwnBasisOffer(const LpBasis& basis,
                                                HighsBasis& converted,
                                                bool& consistent) {
  // beginBasisOffer with the basis's own tag
  BeersSimplexStartTag tag;
  if (basis.payload_source != BeersLpSource::kNone) {
    tag.kind = int32_t(basis.payload_source);
    tag.tags[0] = basis.payload_tags[0];
    tag.tags[1] = basis.payload_tags[1];
  }
  offered_tag_ = tag;
  basis_offered_ = false;
  basis_taken_ = false;
  if (routes_ && !keep_retained_) {
    syncTolerances();
    basis_taken_ = offerToRoutes(basis);
  }
  if (basis_taken_ && basis.exact) {
    // isBasisConsistent of the statuses the object would install
    const HighsLp& lp = *s_.lp_;
    consistent = basis.col_status.size() == size_t(lp.num_col_) &&
                 basis.row_status.size() == size_t(lp.num_row_);
    if (consistent) {
      HighsInt num_basic = 0;
      for (const LpBasisStatus st : basis.col_status)
        num_basic += st == LpBasisStatus::kBasic;
      for (const LpBasisStatus st : basis.row_status)
        num_basic += st == LpBasisStatus::kBasic;
      consistent = num_basic == lp.num_row_;
    }
    return true;
  }
  lp_iface_conversions::basisToObject(basis, converted);
  return false;
}

bool BeersSimplexRoutesHost::offerBasisToRoutes(const HighsBasis& basis) {
  LpBasis& offered = offered_;
  lp_iface_conversions::basisFromObject(basis, offered);
  if (offered_tag_.kind != 0) {
    offered.payload_source = BeersLpSource(offered_tag_.kind);
    offered.payload_tags[0] = offered_tag_.tags[0];
    offered.payload_tags[1] = offered_tag_.tags[1];
  }
  return offerToRoutes(offered);
}

bool BeersSimplexRoutesHost::offerToRoutes(const LpBasis& offered) {
  // The store as it is before this basis: taken, the routes hold the
  // basis and the store stays the object's present basis
  if (!routes_hold_basis_) {
    if (*s_.pending_ & kBeersSimplexPartBasis) {
      s_.exportParts(kBeersSimplexPartBasis, *s_.solution_, *s_.basis_);
      *s_.pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    }
    store_ = *s_.basis_;
  }
  routes_hold_basis_ = true;
  const bool taken = routes_->setBasis(offered);
  basis_offered_ = true;
  if (!taken) {
    // The routes handed their state over (into store_): it is the object's
    // basis until the object installs the new one
    routes_pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    *s_.pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    *s_.basis_ = store_;
    routes_hold_basis_ = false;
  }
  return taken;
}

// ---- Starts, iterates and the routes' other services ---------------------------

namespace beers_simplex_detail {
// The routes' start tag of the caller's, with the caller's holder moved in
// (HolderScope moves it back): its count stays the caller's, which the
// start store reads as the liveness of the kept state.
struct HolderScope {
  LpStartTag tag;
  std::shared_ptr<void>* slot;
  explicit HolderScope(const BeersSimplexStartTag& from) : slot(from.holder) {
    tag.source = BeersLpSource(from.kind);
    tag.tags[0] = from.tags[0];
    tag.tags[1] = from.tags[1];
    if (slot) tag.holder = std::move(*slot);
  }
  ~HolderScope() {
    if (slot) *slot = std::move(tag.holder);
  }
};
}  // namespace beers_simplex_detail

void BeersSimplexRoutesHost::keepStart(BeersSimplexStartTag& tag) {
  if (!routes_) return;
  syncTolerances();
  beers_simplex_detail::HolderScope scope(tag);
  routes_->keepStart(scope.tag);
}

void BeersSimplexRoutesHost::releaseStart(const BeersSimplexStartTag& tag) {
  if (!routes_) return;
  syncTolerances();
  beers_simplex_detail::HolderScope scope(tag);
  routes_->releaseStart(scope.tag);
}

void BeersSimplexRoutesHost::preferStart(const BeersSimplexStartTag& tag) {
  if (!routes_) return;
  syncTolerances();
  beers_simplex_detail::HolderScope scope(tag);
  routes_->preferStart(scope.tag);
}

size_t BeersSimplexRoutesHost::retainedBytes() const {
  return routes_ ? routes_->retainedBytes() : 0;
}

HighsStatus BeersSimplexRoutesHost::putRetainedIterate(const uint32_t hints) {
  if (!routes_) return HighsStatus::kWarning;
  syncTolerances();
  return routes_->saveIterateForHints(hints) == LpReturn::kOk
             ? HighsStatus::kOk
             : HighsStatus::kWarning;
}

void BeersSimplexRoutesHost::deferDualExport() {
  if (routes_) routes_->deferDualExport();
}

void BeersSimplexRoutesHost::dropRetainedStates() {
  if (!routes_ || keep_retained_) return;
  syncTolerances();
  // The live state hands its basis to the store, then the object's parts
  // are its own again
  keepRoutedAnswer();
  routes_->dropEngineState();
  syncObject();
}
bool BeersSimplexRoutesHost::basisInverseRowDense(const HighsLp& /*lp*/,
                                                  const HighsInt row,
                                                  double* row_vector,
                                                  HighsStatus& status) {
  if (!routes_ || !routes_->hasLive()) return false;
  LpReturn lp_status = LpReturn::kOk;
  routes_->basisInverseRowDense(LpIndex(row), row_vector, lp_status);
  status = lp_status == LpReturn::kOk ? HighsStatus::kOk : HighsStatus::kError;
  return true;
}

bool BeersSimplexRoutesHost::reducedRow(const HighsLp& lp, const HighsInt row,
                                        const double* basis_inverse_row,
                                        double* row_vector, HighsInt* num_nz,
                                        HighsInt* indices, HighsStatus& status) {
  if (!routes_ || !routes_->hasLive()) return false;
  LpReturn lp_status = LpReturn::kOk;
  routes_->tableauRowDense(LpIndex(row), row_vector, basis_inverse_row,
                           lp_status);
  status = lp_status == LpReturn::kOk ? HighsStatus::kOk : HighsStatus::kError;
  if (lp_status != LpReturn::kOk) {
    if (num_nz) *num_nz = 0;
    return true;
  }
  if (num_nz) {
    *num_nz = 0;
    for (HighsInt j = 0; j < lp.num_col_; ++j)
      if (row_vector[j] != 0) {
        if (indices) indices[*num_nz] = j;
        ++*num_nz;
      }
  }
  return true;
}

bool BeersSimplexRoutesHost::reducedColumn(const HighsLp& lp, const HighsInt col,
                                           double* col_vector, HighsInt* num_nz,
                                           HighsInt* indices, HighsStatus& status) {
  if (!routes_ || !routes_->hasLive()) return false;
  LpReturn lp_status = LpReturn::kOk;
  routes_->tableauColumnDense(LpIndex(col), col_vector, lp_status);
  status = lp_status == LpReturn::kOk ? HighsStatus::kOk : HighsStatus::kError;
  if (num_nz) {
    *num_nz = 0;
    if (lp_status == LpReturn::kOk)
      for (HighsInt i = 0; i < lp.num_row_; ++i)
        if (col_vector[i] != 0) {
          if (indices) indices[*num_nz] = i;
          ++*num_nz;
        }
  }
  return true;
}
