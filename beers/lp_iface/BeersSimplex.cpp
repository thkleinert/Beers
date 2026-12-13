// The Beers LP engine as the simplex solver of a Beers object (see
// BeersSimplex.h)
// Available under the MIT License; see LICENSE.
#include "beers/lp_iface/BeersSimplex.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

#include "Beers.h"
#include "beers/lp/DualSimplex.h"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "lp_data/BeersLpSolverObject.h"
#include "lp_data/BeersModelUtils.h"
#include "lp_data/BeersSolution.h"
#include "presolve/PresolveComponent.h"
#include "util/BeersUtils.h"

// What one engine solve gave: the result of the attempt that ended it,
// the iterations of every attempt, and whether the answer is one the
// object may report (Optimal, Infeasible with a ray, Unbounded with a
// ray, Cutoff, the caller's limits, an interrupt).
struct BeersSimplex::Outcome {
  beers::lp::Result res;
  LpCount iterations = 0;
  bool answered = false;
  bool has_state = false;
  BeersModelStatus model_status = BeersModelStatus::kUnknown;
};

struct BeersSimplex::PollContext {
  BeersSimplex* self = nullptr;
  BeersCallback* callback = nullptr;
  BeersInt iteration_base = 0;
};

namespace {

// The neutral model of a BeersLp (column-wise; integrality is not part
// of an LP solve).
void lpModelOf(const BeersLp& lp, LpModel& model) {
  model.clear();
  const BeersSparseMatrix* matrix = &lp.a_matrix_;
  BeersSparseMatrix colwise;
  if (!lp.a_matrix_.isColwise()) {
    colwise = lp.a_matrix_;
    colwise.num_col_ = lp.num_col_;
    colwise.num_row_ = lp.num_row_;
    colwise.ensureColwise();
    matrix = &colwise;
  }
  model.num_col = LpIndex(lp.num_col_);
  model.num_row = LpIndex(lp.num_row_);
  model.sense = lp.sense_ == ObjSense::kMaximize ? LpSense::kMaximize
                                                 : LpSense::kMinimize;
  model.offset = lp.offset_;
  model.col_cost = lp.col_cost_;
  model.col_lower = lp.col_lower_;
  model.col_upper = lp.col_upper_;
  model.row_lower = lp.row_lower_;
  model.row_upper = lp.row_upper_;
  model.a_start.assign(matrix->start_.begin(), matrix->start_.end());
  if (model.a_start.empty()) model.a_start.assign(1, 0);
  const size_t nnz = size_t(model.a_start.back());
  model.a_index.assign(matrix->index_.begin(),
                       matrix->index_.begin() +
                           std::min(nnz, matrix->index_.size()));
  model.a_value.assign(matrix->value_.begin(),
                       matrix->value_.begin() +
                           std::min(nnz, matrix->value_.size()));
}

void toLpBasis(const BeersBasis& from, LpBasis& to) {
  to.clear();
  to.valid = from.valid || from.useful;
  // A caller's alien basis (or one that is only useful) may be singular
  // or have the wrong number of basic variables: the engine repairs it.
  to.exact = from.valid && !from.alien;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); ++j)
    to.col_status[j] = static_cast<LpBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); ++i)
    to.row_status[i] = static_cast<LpBasisStatus>(from.row_status[i]);
}

void fromLpBasis(const LpBasis& from, BeersBasis& to) {
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); ++j)
    to.col_status[j] = static_cast<BeersBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); ++i)
    to.row_status[i] = static_cast<BeersBasisStatus>(from.row_status[i]);
}

// An answer the object may report: anything else is left unanswered.
bool answeredStatus(const beers::lp::Result& res) {
  switch (res.status) {
    case beers::lp::Status::kOptimal:
    case beers::lp::Status::kCutoff:
    case beers::lp::Status::kTimeLimit:
    case beers::lp::Status::kInterrupted:
      return true;
    case beers::lp::Status::kInfeasible:
      return res.hasRay;
    case beers::lp::Status::kUnbounded:
      return true;
    case beers::lp::Status::kIterationLimit:
      // The engine's own cap is a stall, not the caller's limit.
      return !res.internalCap;
    default:
      return false;
  }
}

BeersModelStatus modelStatusOf(const beers::lp::Result& res) {
  switch (res.status) {
    case beers::lp::Status::kOptimal:
      return BeersModelStatus::kOptimal;
    case beers::lp::Status::kCutoff:
      return BeersModelStatus::kObjectiveBound;
    case beers::lp::Status::kInfeasible:
      return BeersModelStatus::kInfeasible;
    case beers::lp::Status::kUnbounded:
      return BeersModelStatus::kUnbounded;
    case beers::lp::Status::kIterationLimit:
      return BeersModelStatus::kIterationLimit;
    case beers::lp::Status::kTimeLimit:
      return BeersModelStatus::kTimeLimit;
    case beers::lp::Status::kInterrupted:
      return BeersModelStatus::kInterrupt;
    default:
      return BeersModelStatus::kUnknown;
  }
}

// Method values of beers::lp::Method, passed as int through the header.
int methodFor(const BeersSimplexSolveKind kind, const BeersOptions& options,
              const bool has_start) {
  switch (kind) {
    case BeersSimplexSolveKind::kPrimalSettle:
      // An unbounded verdict needs a feasible point and a ray: primal
      // phase 1 and 2.
      return int(beers::lp::Method::kPrimal);
    case BeersSimplexSolveKind::kPostsolveCleanup:
    case BeersSimplexSolveKind::kIpmCleanup:
      // From the postsolved or crossover basis: primal phase 2 when it is
      // primal feasible, else the dual path.
      return int(has_start ? beers::lp::Method::kPrimalIfFeasible
                           : beers::lp::Method::kAuto);
    default:
      break;
  }
  // A primal request is a speed choice for a start the caller holds
  // primal feasible; from the slack basis the dual path is the faster one.
  if (options.simplex_strategy == kSimplexStrategyPrimal && has_start)
    return int(beers::lp::Method::kPrimalIfFeasible);
  return int(beers::lp::Method::kAuto);
}

}  // namespace

// ---- The routes over the object ----------------------------------------------

namespace beers_simplex_detail {

// The object's rule for the nonbasic statuses of entries whose bounds
// changed, applied to a basis the object does not hold itself.
void nonbasicStatusRule(const BeersLp& lp,
                        const BeersIndexCollection& changed, bool cols,
                        BeersBasis& basis);

// The object's basis as the neutral one (the adapter's conversion: exact
// unless alien, no payload).
void fromBeersBasis(const BeersBasis& from, LpBasis& to) {
  to.valid = from.valid;
  to.exact = !from.alien;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = static_cast<LpBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = static_cast<LpBasisStatus>(from.row_status[i]);
  to.payload_source = BeersLpSource::kNone;
  to.payload_values.clear();
  to.payload_tags[0] = to.payload_tags[1] = -1;
}

// The neutral basis as the object's (the adapter's conversion).
void toBeersBasis(const LpBasis& from, BeersBasis& to) {
  to.valid = from.valid;
  to.alien = !from.exact;
  to.was_alien = !from.exact;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = static_cast<BeersBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = static_cast<BeersBasisStatus>(from.row_status[i]);
}

// The deletion mask of an index collection (num entries before the
// deletion).
void deletionMask(const BeersIndexCollection& c, BeersInt num,
                  std::vector<uint8_t>& del) {
  del.assign(size_t(num), 0);
  if (c.is_interval_) {
    for (BeersInt i = std::max<BeersInt>(c.from_, 0);
         i <= c.to_ && i < num; ++i)
      del[size_t(i)] = 1;
  } else if (c.is_set_) {
    for (BeersInt k = 0; k < c.set_num_entries_; ++k) {
      const BeersInt i = c.set_[size_t(k)];
      if (i >= 0 && i < num) del[size_t(i)] = 1;
    }
  } else if (c.is_mask_) {
    for (BeersInt i = 0; i < num && i < BeersInt(c.mask_.size()); ++i)
      if (c.mask_[size_t(i)]) del[size_t(i)] = 1;
  }
}

BeersModelStatus modelStatusOfRoute(const LpStatus status) {
  switch (status) {
    case LpStatus::kOptimal:
      return BeersModelStatus::kOptimal;
    case LpStatus::kObjectiveCutoff:
      return BeersModelStatus::kObjectiveBound;
    case LpStatus::kInfeasible:
      return BeersModelStatus::kInfeasible;
    case LpStatus::kUnbounded:
      return BeersModelStatus::kUnbounded;
    case LpStatus::kIterationLimit:
      return BeersModelStatus::kIterationLimit;
    case LpStatus::kTimeLimit:
      return BeersModelStatus::kTimeLimit;
    case LpStatus::kInterrupted:
    case LpStatus::kWorkLimit:
      return BeersModelStatus::kInterrupt;
    case LpStatus::kError:
      return BeersModelStatus::kSolveError;
    default:
      return BeersModelStatus::kUnknown;
  }
}

// beersStatusFromBeersModelStatus(modelStatusOfRoute(status)) without the
// call (once per routes answer)
BeersStatus callStatusOfRoute(const LpStatus status) {
  switch (status) {
    case LpStatus::kOptimal:
    case LpStatus::kObjectiveCutoff:
    case LpStatus::kInfeasible:
    case LpStatus::kUnbounded:
      return BeersStatus::kOk;
    case LpStatus::kError:
      return BeersStatus::kError;
    default:
      return BeersStatus::kWarning;
  }
}

}  // namespace beers_simplex_detail

BeersSimplex::BeersSimplex() {
  dual_ray_.clear();
  primal_ray_.clear();
  stats_.initialise();
  stats_.valid = false;
}

BeersSimplex::~BeersSimplex() = default;

bool BeersSimplex::prepare(const BeersLp& lp, const BeersOptions& options,
                           const bool foreign) {
  const bool same =
      ds_ && !stale_ && !foreign && !foreign_ && loaded_lp_ == &lp &&
      ds_->numCol() == int(lp.num_col_) && ds_->numRow() == int(lp.num_row_) &&
      loaded_sense_ == int(lp.sense_) && loaded_offset_ == lp.offset_ &&
      loaded_primal_tolerance_ == options.primal_feasibility_tolerance &&
      loaded_dual_tolerance_ == options.dual_feasibility_tolerance &&
      loaded_seed_ == options.random_seed;
  if (same) return true;
  ds_.reset();
  loaded_lp_ = nullptr;
  state_ok_ = false;
  log_complete_ = false;
  has_saved_ = false;
  dirty_.clear();
  basic_index_.clear();
  if (options.primal_feasibility_tolerance <= 0 ||
      options.dual_feasibility_tolerance <= 0)
    return false;
  std::unique_ptr<beers::lp::DualSimplex> ds(new beers::lp::DualSimplex);
  // The configuration of an engine that answers alone (the cold route's):
  // certified infeasibility, the standalone recoveries, entry perturbation
  // on every solve, and the engine's own restarts before a decline.
  ds->tolerances().primal = options.primal_feasibility_tolerance;
  ds->tolerances().dual = options.dual_feasibility_tolerance;
  ds->config().certifiedInfeasible = true;
  ds->config().standalone = true;
  ds->config().entryPerturb = true;
  ds->config().perturbColdSolves = true;
  ds->config().recoverDeclines = true;
  ds->config().seed = uint64_t(uint32_t(options.random_seed));
  LpModel model;
  lpModelOf(lp, model);
  if (!ds->load(model)) return false;
  ds_ = std::move(ds);
  ++counts_.loads;
  loaded_lp_ = &lp;
  foreign_ = foreign;
  stale_ = false;
  loaded_sense_ = int(lp.sense_);
  loaded_offset_ = lp.offset_;
  loaded_primal_tolerance_ = options.primal_feasibility_tolerance;
  loaded_dual_tolerance_ = options.dual_feasibility_tolerance;
  loaded_seed_ = options.random_seed;
  meter_.seen = 0;
  return true;
}

void BeersSimplex::chargeWork() {
  if (!ds_) return;
  // The node route's calibration: one engine tick costs about the wall of
  // one built-in tick.
  ticks_ += meter_.charge(ds_->factor().iterationWork()) * kBeersLpTickScale;
  noteSolveStats();
}

bool BeersSimplex::pollCallback(void* data, LpCount iterations) {
  PollContext& c = *static_cast<PollContext*>(data);
  c.self->chargeWork();
  BeersCallback& cb = *c.callback;
  if (!cb.user_callback || !cb.active[kCallbackSimplexInterrupt]) return false;
  cb.clearBeersCallbackOutput();
  cb.data_out.simplex_iteration_count =
      c.iteration_base + BeersInt(iterations);
  return cb.callbackAction(kCallbackSimplexInterrupt, "Simplex interrupt");
}

void BeersSimplex::runEngine(const BeersLp& lp, const BeersBasis* start,
                             const bool warm, const bool direct,
                             const int method,
                             const beers::lp::Request& request,
                             Outcome& outcome) {
  beers::lp::DualSimplex& ds = *ds_;
  const auto start_time = std::chrono::steady_clock::now();
  beers::lp::Request req = request;
  req.method = beers::lp::Method(method);
  beers::lp::Edits edits;
  edits.colLower = lp.col_lower_.data();
  edits.colUpper = lp.col_upper_.data();
  edits.rowLower = lp.row_lower_.data();
  edits.rowUpper = lp.row_upper_.data();
  LpBasis basis;
  if (start) toLpBasis(*start, basis);
  if (warm) {
    ++counts_.warm;
    // The edit log is complete only between direct answers: an entry
    // through the object's skeleton may write the LP in place without a
    // hook (infinite costs, user scaling, a fixed-discrete solve, the
    // dual-ray re-solve's costs), so those solves, and the first direct
    // answer after one, compare every bound and cost with the state.
    if (!log_complete_ || dirty_.overflow()) {
      edits.full = true;
      edits.colCost = lp.col_cost_.data();
    } else {
      for (LpIndex j : dirty_.list(0))
        edits.cols.push_back(
            {j, lp.col_lower_[size_t(j)], lp.col_upper_[size_t(j)]});
      for (LpIndex i : dirty_.list(1))
        edits.rows.push_back(
            {i, lp.row_lower_[size_t(i)], lp.row_upper_[size_t(i)]});
      for (LpIndex j : dirty_.list(2))
        edits.costs.push_back({j, lp.col_cost_[size_t(j)]});
    }
    outcome.res = ds.solve(edits, req);
    lpRouteTallySmallPivotRestart(outcome.res.smallPivotRestart);
  } else {
    if (basis.valid)
      ++counts_.from_basis;
    else
      ++counts_.from_slack;
    edits.full = true;
    edits.colCost = lp.col_cost_.data();
    outcome.res = ds.solveFromBasis(basis, req,
                                    beers::lp::WeightMode::kExactIfSmall, &edits);
    lpRouteTallySmallPivotRestart(outcome.res.smallPivotRestart);
  }
  outcome.iterations = outcome.res.iterations;
  dirty_.clear();
  // After a direct answer the log holds every hooked edit until the next
  // solve; after a skeleton solve it may miss in-place writes (see above).
  log_complete_ = direct;
  // A dual path that gave up is tried once more by the primal simplex
  // (phase 1 and 2), from the start basis (or the slack basis), with what
  // the limits leave: an unbounded LP ends there with a verified ray.
  if (!answeredStatus(outcome.res) &&
      req.method != beers::lp::Method::kPrimal &&
      (req.iterationLimit == kLpCountInf ||
       outcome.iterations < req.iterationLimit)) {
    ++counts_.primal_retries;
    beers::lp::Request again = req;
    again.method = beers::lp::Method::kPrimal;
    if (again.iterationLimit < kLpCountInf)
      again.iterationLimit = req.iterationLimit - outcome.iterations;
    // ... and what the time limit leaves
    if (again.timeLimit < kLpInf)
      again.timeLimit = std::max(
          0.0, req.timeLimit - std::chrono::duration<double>(
                                   std::chrono::steady_clock::now() - start_time)
                                   .count());
    edits.clear();
    edits.full = true;
    edits.colLower = lp.col_lower_.data();
    edits.colUpper = lp.col_upper_.data();
    edits.rowLower = lp.row_lower_.data();
    edits.rowUpper = lp.row_upper_.data();
    edits.colCost = lp.col_cost_.data();
    const LpCount first = outcome.iterations;
    outcome.res = ds.solveFromBasis(basis, again,
                                    beers::lp::WeightMode::kExactIfSmall, &edits);
    lpRouteTallySmallPivotRestart(outcome.res.smallPivotRestart);
    outcome.iterations = first + outcome.res.iterations;
  }
  chargeWork();
  outcome.answered = answeredStatus(outcome.res);
  outcome.has_state = ds.hasState();
  outcome.model_status = outcome.answered ? modelStatusOf(outcome.res)
                                          : BeersModelStatus::kUnknown;
  counts_.iterations += outcome.iterations;
  state_ok_ = outcome.has_state;
  basis_replaced_ = false;
}

void BeersSimplex::engineBasis(BeersBasis& basis) const {
  LpBasis lp_basis;
  const beers::lp::DualState& s = ds_->state();
  const int n = ds_->numCol(), m = ds_->numRow();
  basis.col_status.resize(size_t(n));
  basis.row_status.resize(size_t(m));
  for (int v = 0; v < n + m; ++v) {
    BeersBasisStatus status = BeersBasisStatus::kLower;
    switch (s.status[size_t(v)]) {
      case beers::lp::kVarBasic:
        status = BeersBasisStatus::kBasic;
        break;
      case beers::lp::kVarUpper:
        status = BeersBasisStatus::kUpper;
        break;
      case beers::lp::kVarFree:
        status = BeersBasisStatus::kZero;
        break;
      case beers::lp::kVarFixed:
        // The built-in's convention for a fixed variable: by the sign
        // of its dual (a row's dual is reported with the opposite sign)
        if (v < n)
          status = ds_->colDual(v) >= 0 ? BeersBasisStatus::kLower
                                        : BeersBasisStatus::kUpper;
        else
          status = ds_->rowDual(v - n) <= 0 ? BeersBasisStatus::kLower
                                            : BeersBasisStatus::kUpper;
        break;
      default:
        break;
    }
    if (v < n)
      basis.col_status[size_t(v)] = status;
    else
      basis.row_status[size_t(v - n)] = status;
  }
}

bool BeersSimplex::basisIsEngineState(const BeersBasis& basis) const {
  if (!ds_ || !ds_->hasState()) return false;
  const int n = ds_->numCol(), m = ds_->numRow();
  if (basis.col_status.size() != size_t(n) ||
      basis.row_status.size() != size_t(m))
    return false;
  BeersBasis engine;
  engineBasis(engine);
  return engine.col_status == basis.col_status &&
         engine.row_status == basis.row_status;
}

void BeersSimplex::exportAnswer(const BeersLp& lp, const Outcome& outcome,
                                BeersSolution& solution, BeersBasis& basis) {
  const size_t n = size_t(lp.num_col_), m = size_t(lp.num_row_);
  if (outcome.has_state) {
    ds_->getColValues(solution.col_value);
    ds_->getRowValues(solution.row_value);
    ds_->getColDuals(solution.col_dual);
    ds_->getRowDuals(solution.row_dual);
    engineBasis(basis);
  } else {
    solution.col_value.assign(n, 0);
    solution.row_value.assign(m, 0);
    solution.col_dual.assign(n, 0);
    solution.row_dual.assign(m, 0);
  }
  // Ray records are kept until an edit, a new basis or a clear drops
  // them, as the built-in keeps its own (the object saves and restores the
  // primal ray around the cost change of its dual-ray re-solve): a solve
  // sets the record of the ray it found.
  if (outcome.answered &&
      outcome.res.status == beers::lp::Status::kInfeasible) {
    // The object's dual ray is the engine's Farkas multipliers negated
    // (the engine exports w = -ybar), recorded by value: the object reads
    // it through dualRaySparse and the values, never as a row of B^-1
    // (the index and sign only mark the record as holding a ray).
    LpSparseVector ray;
    if (ds_->farkasRay(ray)) {
      dual_ray_.index = 0;
      dual_ray_.sign = 1;
      dual_ray_.value.assign(m, 0);
      for (LpIndex k = 0; k < ray.count; ++k) {
        const LpIndex i = ray.index[size_t(k)];
        dual_ray_.value[size_t(i)] = -ray.array[size_t(i)];
      }
    }
  }
  if (outcome.answered &&
      outcome.res.status == beers::lp::Status::kUnbounded) {
    std::vector<double> ray;
    if (ds_->primalRay(ray) && ray.size() == n) {
      primal_ray_.index = 0;
      primal_ray_.sign = 1;
      primal_ray_.value = ray;
    }
  }
}

BeersStatus BeersSimplex::solve(BeersLpSolverObject& solver_object,
                                const BeersSimplexSolveKind kind) {
  // A skeleton solve outside resolve on an LP whose routes hold a state:
  // they hand it over first (as for any request they do not take)
  if (routes_ && routes_->hasLive()) {
    routes_->abandonLive();
    syncObject();
  }
  ++counts_.solves;
  ++counts_.kinds[int(kind)];
  // Ray records describe the last answer only
  clearRayRecords();
  BeersLp& lp = solver_object.lp_;
  const BeersOptions& options = solver_object.options_;
  BeersBasis& basis = solver_object.basis_;
  BeersSolution& solution = solver_object.solution_;
  BeersInfo& info = solver_object.beers_info_;
  const bool foreign = kind == BeersSimplexSolveKind::kReduced;
  Outcome outcome;
  bool loaded = prepare(lp, options, foreign);
  const bool has_start =
      (basis.valid || basis.useful) &&
      basis.col_status.size() == size_t(lp.num_col_) &&
      basis.row_status.size() == size_t(lp.num_row_);
  if (loaded) {
    const bool warm = !foreign && state_ok_ && ds_->hasState() &&
                      (!basis_replaced_ || basisIsEngineState(basis));
    beers::lp::Request request;
    // The skeleton's limits, as the built-in reads them: the iteration
    // count is cumulative over the run, the time limit on its run clock,
    // the objective bound a dual cutoff when minimising.
    if (options.simplex_iteration_limit < kBeersIInf)
      request.iterationLimit = std::max<LpCount>(
          0, LpCount(options.simplex_iteration_limit) -
                 LpCount(info.simplex_iteration_count));
    if (options.time_limit < kBeersInf)
      request.timeLimit =
          std::max(0.0, options.time_limit - solver_object.timer_.read());
    if (options.objective_bound < kBeersInf &&
        lp.sense_ == ObjSense::kMinimize)
      request.cutoff = options.objective_bound;
    PollContext poll;
    poll.self = this;
    poll.callback = &solver_object.callback_;
    poll.iteration_base = info.simplex_iteration_count;
    if (solver_object.callback_.user_callback &&
        solver_object.callback_.active[kCallbackSimplexInterrupt]) {
      request.poll = &BeersSimplex::pollCallback;
      request.pollData = &poll;
    }
    runEngine(lp, has_start && !warm ? &basis : nullptr, warm, false,
              methodFor(kind, options, has_start || warm), request, outcome);
  }
  exportAnswer(lp, outcome, solution, basis);
  info.simplex_iteration_count += BeersInt(outcome.iterations);
  solver_object.model_status_ = outcome.model_status;
  const bool point = outcome.has_state;
  // The values of an unanswered solve of the presolved LP are kept valid:
  // postsolve needs a primal solution, and the clean-up solve of the
  // original LP from the postsolved basis is its second chance.
  solution.value_valid =
      point && (outcome.answered || kind == BeersSimplexSolveKind::kReduced);
  solution.dual_valid = solution.value_valid;
  if (point) {
    basis.valid = true;
    basis.alien = false;
    basis.useful = true;
    basis.was_alien = false;
    basis.debug_origin_name = "Beers LP simplex";
    info.basis_validity = kBasisValidityValid;
  }
  // The objective of the point the solve ended at, as the built-in
  // reports it for every status
  info.objective_function_value =
      point ? lp.objectiveValue(solution.col_value) : 0;
  if (solution.value_valid)
    getLpKktFailures(options, lp, solution, basis, info);
  else {
    info.primal_solution_status = kSolutionStatusNone;
    info.dual_solution_status = kSolutionStatusNone;
  }
  if (outcome.model_status == BeersModelStatus::kOptimal) {
    info.num_complementarity_violations = 0;
    info.max_complementarity_violation = 0;
  }
  if (!outcome.answered) ++counts_.unanswered;
  lpRouteTallySeamSimplex(outcome.iterations, outcome.answered);
  return beersStatusFromBeersModelStatus(outcome.model_status);
}

BeersStatus BeersSimplex::resolve(BeersSimplexResolveState& state,
                                  const BeersSimplexRequest& request) {
  note_ = BeersSimplexAnswerNote();
  // An LP object with routes: they see every request first
  if (routes_) return ownResolve(state, request);
  // Ray records describe the last answer only (the skeleton's solve
  // clears them again)
  clearRayRecords();
  if (!state.direct_path_admissible) {
    ++counts_.skeleton;
    return request.entry == BeersSimplexEntry::kRun ? state.beers.run()
                                                    : state.beers.optimizeLp();
  }
  return directResolve(state, request);
}

BeersStatus BeersSimplex::directResolve(BeersSimplexResolveState& state,
                                        const BeersSimplexRequest& request) {
  clearRayRecords();
  // The direct path: the incumbent LP from its useful basis (or the
  // engine's own state), with the completed request's limits. The
  // previous answer stays exportable while the engine runs (a callback
  // may read it): the held parts are replaced only once this answer is
  // complete.
  ++counts_.direct;
  state.answered_directly = true;
  if (!state.timer.running()) state.timer.start();
  const BeersLp& lp = state.lp;
  const BeersOptions& options = state.options;
  state.info.invalidate();
  Outcome outcome;
  // The object's basis statuses as they are now: the held ones while the
  // basis is pending.
  BeersBasis current = state.basis;
  if (state.pending_parts & kBeersSimplexPartBasis) {
    current.col_status = held_basis_.col_status;
    current.row_status = held_basis_.row_status;
  }
  if (prepare(lp, options, false)) {
    const bool warm = state_ok_ && ds_->hasState() &&
                      (!basis_replaced_ || basisIsEngineState(current));
    beers::lp::Request req;
    if (request.iteration_limit != BeersSimplexRequest::kNoIterationLimit)
      req.iterationLimit = LpCount(request.iteration_limit);
    if (request.time_limit < kBeersInf) req.timeLimit = request.time_limit;
    if (request.objective_cutoff < kBeersInf &&
        lp.sense_ == ObjSense::kMinimize)
      req.cutoff = request.objective_cutoff;
    PollContext poll;
    poll.self = this;
    poll.callback = &state.callback;
    poll.iteration_base = 0;
    if (state.callback.user_callback &&
        state.callback.active[kCallbackSimplexInterrupt]) {
      req.poll = &BeersSimplex::pollCallback;
      req.pollData = &poll;
    }
    // The basis is valid and useful by the predicate.
    runEngine(lp, warm ? nullptr : &current, warm, true,
              methodFor(BeersSimplexSolveKind::kIncumbent, options, true), req,
              outcome);
  }
  // The answer into the held parts, then what the skeleton's KKT check
  // writes, on the same vectors.
  BeersSolution answer;
  BeersBasis answer_basis = current;
  exportAnswer(lp, outcome, answer, answer_basis);
  answer.value_valid = outcome.has_state && outcome.answered;
  answer.dual_valid = answer.value_valid;
  answer_basis.valid = true;
  answer_basis.alien = false;
  answer_basis.useful = true;
  answer_basis.was_alien = false;
  answer_basis.debug_origin_name = "Beers LP simplex";
  state.model_status = outcome.model_status;
  state.info.simplex_iteration_count = BeersInt(outcome.iterations);
  state.info.ipm_iteration_count = 0;
  state.info.crossover_iteration_count = 0;
  state.info.basis_validity = kBasisValidityValid;
  state.info.objective_function_value =
      outcome.has_state ? lp.objectiveValue(answer.col_value) : 0;
  lpKktCheck(state.model_status, state.info, lp, answer, answer_basis,
             options, "");
  if (!answer.value_valid) {
    state.info.primal_solution_status = kSolutionStatusNone;
    state.info.dual_solution_status = kSolutionStatusNone;
  }
  state.info.valid = true;
  // Flags eagerly, vectors held back
  state.solution.value_valid = answer.value_valid;
  state.solution.dual_valid = answer.dual_valid;
  state.basis.valid = answer_basis.valid;
  state.basis.alien = false;
  state.basis.useful = true;
  state.basis.was_alien = false;
  state.basis.debug_origin_name = answer_basis.debug_origin_name;
  held_solution_ = std::move(answer);
  held_basis_ = std::move(answer_basis);
  if (!outcome.answered) ++counts_.unanswered;
  lpRouteTallySeamSimplex(outcome.iterations, outcome.answered);
  state.pending_parts = kBeersSimplexPartAll;
  return beersStatusFromBeersModelStatus(state.model_status);
}

void BeersSimplex::exportParts(uint8_t parts, BeersSolution& solution,
                               BeersBasis& basis) {
  ++counts_.exports;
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
      basis.col_status.resize(held.col_status.size());
      for (size_t j = 0; j < held.col_status.size(); ++j)
        basis.col_status[j] = static_cast<BeersBasisStatus>(held.col_status[j]);
      basis.row_status.resize(held.row_status.size());
      for (size_t i = 0; i < held.row_status.size(); ++i)
        basis.row_status[i] = static_cast<BeersBasisStatus>(held.row_status[i]);
    }
    routes_pending_ &= static_cast<uint8_t>(~routed);
    parts &= static_cast<uint8_t>(~routed);
  }
  if (parts & kBeersSimplexPartPrimal) {
    solution.col_value = held_solution_.col_value;
    solution.row_value = held_solution_.row_value;
  }
  if (parts & kBeersSimplexPartDual) {
    solution.col_dual = held_solution_.col_dual;
    solution.row_dual = held_solution_.row_dual;
  }
  if (parts & kBeersSimplexPartBasis) {
    basis.col_status = held_basis_.col_status;
    basis.row_status = held_basis_.row_status;
  }
}

void BeersSimplex::clear() {
  ds_.reset();
  loaded_lp_ = nullptr;
  foreign_ = false;
  stale_ = true;
  state_ok_ = false;
  basis_replaced_ = false;
  log_complete_ = false;
  dirty_.clear();
  held_solution_ = BeersSolution();
  held_basis_ = BeersBasis();
  saved_.reset();
  has_saved_ = false;
  basic_index_.clear();
  clearRayRecords();
  // The statistics record goes with the solver data, as the built-in's
  stats_.initialise();
}

void BeersSimplex::invalidate() {
  state_ok_ = false;
  log_complete_ = false;
  dirty_.clear();
  stats_.initialise();
}

void BeersSimplex::setLpName(const std::string& /*name*/) {}

bool BeersSimplex::pivotThresholdAfterSolve(double& /*threshold*/) const {
  return false;
}

void BeersSimplex::noteEdits(const int kind, const BeersLp& lp,
                             const BeersIndexCollection& changed) {
  // Ray records stay until the next solve, as the built-in keeps its own
  // across bound and cost edits
  if (!state_ok_ || dirty_.overflow()) return;
  const LpIndex dim = LpIndex(kind == 1 ? lp.num_row_ : lp.num_col_);
  const size_t total = size_t(lp.num_col_) + size_t(lp.num_row_);
  if (changed.is_interval_) {
    dirty_.noteRange(kind, LpIndex(changed.from_), LpIndex(changed.to_), dim,
                     total);
  } else if (changed.is_set_) {
    std::vector<LpIndex> set(changed.set_.begin(),
                             changed.set_.begin() + changed.set_num_entries_);
    dirty_.note(kind, LpIndex(set.size()), set.data(), dim, total);
  } else if (changed.is_mask_) {
    std::vector<LpIndex> set;
    for (BeersInt k = 0; k < BeersInt(changed.mask_.size()); ++k)
      if (changed.mask_[size_t(k)]) set.push_back(LpIndex(k));
    dirty_.note(kind, LpIndex(set.size()), set.data(), dim, total);
  } else {
    dirty_.noteRange(kind, 0, dim - 1, dim, total);
  }
}

void BeersSimplex::structuralEdit() {
  // The engine reloads the LP at the next solve and starts from the
  // object's basis, which the object keeps in step with the edit.
  stale_ = true;
  state_ok_ = false;
  has_saved_ = false;
  dirty_.clear();
  clearRayRecords();
}

// Routes and the object's index types coincide (LpIndex is BeersInt in
// this build), so index arrays pass without a copy.
static_assert(sizeof(LpIndex) == sizeof(BeersInt),
              "the routes read the object's index arrays in place");

namespace beers_simplex_detail {
// An index collection as the routes take an edit: a range, or a set in the
// caller's order (order, when the edit came as a set), or a mask's set.
template <typename Range, typename Set>
void forEdit(const BeersIndexCollection& c, BeersInt dim,
             const BeersInt* order, Range range, Set set) {
  if (c.is_interval_) {
    range(LpIndex(c.from_), LpIndex(c.to_));
  } else if (c.is_set_) {
    set(LpIndex(c.set_num_entries_),
        reinterpret_cast<const LpIndex*>(order ? order : c.set_.data()));
  } else if (c.is_mask_) {
    std::vector<LpIndex> list;
    for (BeersInt k = 0; k < BeersInt(c.mask_.size()); ++k)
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
void rowsAdded(BeersBasis& b, const BeersInt num_new_row) {
  // New rows basic in a useful basis
  if (!b.useful) return;
  b.row_status.resize(b.row_status.size() + size_t(num_new_row),
                      BeersBasisStatus::kBasic);
}
void rowsDeleted(BeersBasis& b, const std::vector<uint8_t>& del) {
  // The entries go; deleting a nonbasic row invalidates the basis
  if (!b.useful || b.row_status.size() != del.size()) return;
  size_t next = 0;
  bool nonbasic = false;
  for (size_t i = 0; i < del.size(); ++i) {
    if (del[i]) {
      if (b.row_status[i] != BeersBasisStatus::kBasic) nonbasic = true;
      continue;
    }
    b.row_status[next++] = b.row_status[i];
  }
  b.row_status.resize(next);
  if (nonbasic) b.valid = false;
}
void colsAdded(BeersBasis& b, const BeersLp& lp, const BeersInt n0) {
  // New columns nonbasic at a bound (the object's rule)
  if (!b.useful) return;
  for (BeersInt j = n0; j < lp.num_col_; ++j) {
    const double lower = lp.col_lower_[size_t(j)];
    const double upper = lp.col_upper_[size_t(j)];
    BeersBasisStatus status = BeersBasisStatus::kZero;
    if (lower == upper)
      status = BeersBasisStatus::kLower;
    else if (!beers_isInfinity(-lower))
      status = !beers_isInfinity(upper) && std::fabs(lower) >= std::fabs(upper)
                   ? BeersBasisStatus::kUpper
                   : BeersBasisStatus::kLower;
    else if (!beers_isInfinity(upper))
      status = BeersBasisStatus::kUpper;
    b.col_status.push_back(status);
  }
}
void colsDeleted(BeersBasis& b, const std::vector<uint8_t>& del) {
  // The entries go; deleting a basic column invalidates the basis
  if (!b.useful || b.col_status.size() != del.size()) return;
  size_t next = 0;
  for (size_t j = 0; j < del.size(); ++j) {
    if (del[j]) {
      if (b.col_status[j] == BeersBasisStatus::kBasic) b.valid = false;
      continue;
    }
    b.col_status[next++] = b.col_status[j];
  }
  b.col_status.resize(next);
}
}  // namespace beers_simplex_detail

void BeersSimplex::beginEdit(const BeersInt rows, const BeersInt cols) {
  edit_rows_ = rows;
  edit_cols_ = cols;
  handed_in_edit_ = false;
}

template <class Rule>
void BeersSimplex::endEdit(Rule rule) {
  edit_rows_ = edit_cols_ = -1;
  // The store, kept apart while the routes hold the basis, takes the
  // object's rule for the edit
  if (routes_hold_basis_) rule(store_);
  if (!handed_in_edit_) return;
  handed_in_edit_ = false;
  // A basis the routes handed over during the edit (of the dimensions
  // before it): the same rule makes it the store's at the new dimensions
  BeersBasis edited;
  beers_simplex_detail::toBeersBasis(handed_, edited);
  edited.useful = true;
  rule(edited);
  LpBasis neutral;
  beers_simplex_detail::fromBeersBasis(edited, neutral);
  neutral.exact = handed_.exact;
  if (setStoreBasis(neutral) != LpReturn::kOk) {
    // As the object's rule left it: no valid basis
    if (routes_hold_basis_)
      store_.valid = false;
    else
      basis_->valid = false;
  }
}

void BeersSimplex::onAddCols(const BeersLp& lp, const BeersBasis&,
                             const BeersSparseMatrix& new_cols) {
  structuralEdit();
  if (!routes_) return;
  syncTolerances();
  const BeersInt k = new_cols.num_col_;
  const BeersInt n0 = lp.num_col_ - k;
  // The object applied its basis rule to its own basis; the store and a
  // basis the routes hand over take the same rule (endEdit)
  LpBasis carried;
  beginEdit(lp.num_row_, n0);
  const bool engine =
      routes_->beforeColAdd(true, LpIndex(lp.num_row_), LpIndex(n0), carried);
  endEdit([&lp, n0](BeersBasis& b) { beers_simplex_detail::colsAdded(b, lp, n0); });
  routes_->afterColAdd(engine, true, carried, LpIndex(k),
                       lp.col_lower_.data() + n0, lp.col_upper_.data() + n0);
  syncObject();
}
void BeersSimplex::onAddRows(const BeersLp& lp, const BeersBasis&,
                             const BeersSparseMatrix& new_rows) {
  const BeersInt k = new_rows.num_row_;
  if (routes_) {
    syncTolerances();
    const BeersInt m0 = lp.num_row_ - k;
    beginEdit(m0, lp.num_col_);
    const bool engine =
        routes_->beforeRowAdd(true, LpIndex(m0), LpIndex(lp.num_col_));
    endEdit([k](BeersBasis& b) { beers_simplex_detail::rowsAdded(b, k); });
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
  // Appended in place to the loaded LP when the engine holds the state of
  // the incumbent LP: the new logicals are basic, as in the object's
  // basis, and the state stays warm. Otherwise the LP is reloaded.
  const bool appendable = ds_ && !stale_ && !foreign_ && state_ok_ &&
                          ds_->hasState() && loaded_lp_ == &lp &&
                          !lp.scale_.has_scaling && new_rows.isRowwise() &&
                          ds_->numRow() + int(k) == int(lp.num_row_);
  if (!appendable) {
    structuralEdit();
    return;
  }
  clearRayRecords();
  const size_t first = size_t(lp.num_row_ - k);
  std::vector<LpIndex> start(new_rows.start_.begin(),
                             new_rows.start_.begin() + k + 1);
  std::vector<LpIndex> index(new_rows.index_.begin(),
                             new_rows.index_.begin() + start.back());
  if (!ds_->appendRows(int(k), lp.row_lower_.data() + first,
                       lp.row_upper_.data() + first, start.data(),
                       index.data(), new_rows.value_.data())) {
    structuralEdit();
    return;
  }
  ++counts_.row_appends;
}
void BeersSimplex::onDeleteCols(const BeersLp& lp,
                                const BeersIndexCollection& deleted) {
  structuralEdit();
  if (!routes_) return;
  syncTolerances();
  std::vector<uint8_t> del;
  beers_simplex_detail::deletionMask(deleted, deleted.dimension_, del);
  LpIndex count = 0;
  for (uint8_t d : del) count += d != 0;
  LpBasis carried;
  beginEdit(lp.num_row_, BeersInt(del.size()));
  const bool engine =
      routes_->beforeColDelete(LpIndex(lp.num_row_), del, carried);
  endEdit([&del](BeersBasis& b) { beers_simplex_detail::colsDeleted(b, del); });
  routes_->afterColDelete(engine, true, carried, count);
  syncObject();
}
void BeersSimplex::onDeleteRows(const BeersLp& lp,
                                const BeersIndexCollection& deleted) {
  structuralEdit();
  if (!routes_) return;
  syncTolerances();
  std::vector<uint8_t> del;
  beers_simplex_detail::deletionMask(deleted, deleted.dimension_, del);
  beginEdit(deleted.dimension_, lp.num_col_);
  const bool engine = routes_->beforeRowDelete(LpIndex(deleted.dimension_),
                                               LpIndex(lp.num_col_), del);
  endEdit([&del](BeersBasis& b) { beers_simplex_detail::rowsDeleted(b, del); });
  routes_->afterRowDelete(engine, true);
  syncObject();
}
void BeersSimplex::onChangeCoefficient(const BeersLp& lp, BeersInt row,
                                       BeersInt col, double) {
  structuralEdit();
  if (!routes_) return;
  syncTolerances();
  if (routes_hold_basis_ && size_t(col) < store_.col_status.size() &&
      store_.col_status[size_t(col)] == BeersBasisStatus::kBasic) {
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
void BeersSimplex::onScaleCol(const BeersLp&, BeersInt, double) {
  structuralEdit();
  if (!routes_) return;
  keepRoutedAnswer();
  routes_->dropEngineState();
  syncObject();
}
void BeersSimplex::onScaleRow(const BeersLp&, BeersInt, double) {
  structuralEdit();
  if (!routes_) return;
  keepRoutedAnswer();
  routes_->dropEngineState();
  syncObject();
}
void BeersSimplex::onChangeCosts(const BeersLp& lp,
                                 const BeersIndexCollection& changed,
                                 const BeersInt* order) {
  noteEdits(2, lp, changed);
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
void BeersSimplex::onChangeColBounds(const BeersLp& lp, const BeersBasis&,
                                     const BeersIndexCollection& changed,
                                     const BeersInt* order) {
  noteEdits(0, lp, changed);
  heldBoundEdit(changed, true);
  if (!routes_) return;
  syncTolerances();
  storeBoundEdit(changed, true);
  beers_simplex_detail::forEdit(
      changed, lp.num_col_, order,
      [&](LpIndex from, LpIndex to) {
        routes_->noteBoundEditRange(true, from, to);
      },
      [&](LpIndex num, const LpIndex* set) {
        routes_->noteBoundEdits(true, num, set);
      });
  syncObject();
}
void BeersSimplex::onChangeRowBounds(const BeersLp& lp, const BeersBasis&,
                                     const BeersIndexCollection& changed,
                                     const BeersInt* order) {
  noteEdits(1, lp, changed);
  heldBoundEdit(changed, false);
  if (!routes_) return;
  syncTolerances();
  storeBoundEdit(changed, false);
  beers_simplex_detail::forEdit(
      changed, lp.num_row_, order,
      [&](LpIndex from, LpIndex to) {
        routes_->noteBoundEditRange(false, from, to);
      },
      [&](LpIndex num, const LpIndex* set) {
        routes_->noteBoundEdits(false, num, set);
      });
  syncObject();
}
void BeersSimplex::onBoundsRepaired(const BeersLp& lp, const BeersBasis& basis,
                                    const std::vector<BeersInt>& cols,
                                    const std::vector<BeersInt>& rows) {
  // Bound edits of the repaired entries: the routes' states, kept starts
  // and saved iterate stay, as for any bound edit
  if (!cols.empty()) {
    BeersIndexCollection changed;
    create(changed, BeersInt(cols.size()), cols.data(), lp.num_col_);
    onChangeColBounds(lp, basis, changed, cols.data());
  }
  if (!rows.empty()) {
    BeersIndexCollection changed;
    create(changed, BeersInt(rows.size()), rows.data(), lp.num_row_);
    onChangeRowBounds(lp, basis, changed, rows.data());
  }
}

void BeersSimplex::keepRoutedAnswer() {
  // The routes' vectors of the last answer become the object's before the
  // routes drop their states, so a reader after the drop sees what it
  // would see with the built-in: the answer, valid as it was
  if (!routes_) return;
  const uint8_t parts = uint8_t(
      routes_pending_ & *pending_ &
      (kBeersSimplexPartPrimal | kBeersSimplexPartDual));
  if (!parts) return;
  exportParts(parts, *solution_, *basis_);
  *pending_ &= static_cast<uint8_t>(~parts);
}

void BeersSimplex::onLpRewritten() {
  // A reload, keeping the ray records: the object's rewrites around a
  // solve (restoring infinite costs, unscaling) leave its answer standing
  stale_ = true;
  state_ok_ = false;
  has_saved_ = false;
  dirty_.clear();
  // The routes' states belong to the LP as it was (a sense or offset
  // change drops them, as any model change)
  if (routes_ && !keep_retained_) {
    keepRoutedAnswer();
    routes_->dropEngineState();
    syncObject();
  }
}

void BeersSimplex::onNewBasis() {
  basis_replaced_ = true;
  clearRayRecords();
  if (!routes_ || keep_retained_ || store_writes_void_) return;
  // A basis set from outside without an offer first (a caller of the
  // plain setBasis): offered now, the object's own basis kept as the store
  // if the routes take it
  if (!basis_offered_) {
    syncTolerances();
    store_writes_void_ = true;
    offerBasisToRoutes(*basis_);
    store_writes_void_ = false;
  }
  basis_offered_ = false;
  syncObject();
}

BeersStatus BeersSimplex::formBasisAndFactor(BeersLpSolverObject& solver_object,
                                             const bool only_from_known_basis) {
  // An alien basis set from outside: the routes are offered it first; a
  // pending engine of theirs repairs it at its next solve. Taken, the
  // object's copy is no longer alien: the routes hold the basis, and the
  // copy is the stand-in that syncObject resets (as an install's repair
  // clears the flag)
  if (routes_ && !only_from_known_basis && !keep_retained_ &&
      !store_writes_void_) {
    bool taken = false;
    if (basis_offered_) {
      taken = basis_taken_;
    } else {
      syncTolerances();
      store_writes_void_ = true;
      taken = offerBasisToRoutes(solver_object.basis_);
      store_writes_void_ = false;
      basis_taken_ = taken;
    }
    if (taken) {
      solver_object.basis_.alien = false;
      return BeersStatus::kOk;
    }
  }
  return installBasis(solver_object.lp_, solver_object.options_,
                      solver_object.basis_);
}

BeersStatus BeersSimplex::installBasis(const BeersLp& lp,
                                       const BeersOptions& options,
                                       BeersBasis& basis) {
  if (!prepare(lp, options, false)) return BeersStatus::kError;
  const bool repair = basis.alien || !basis.valid;
  // The statuses as given: an alien basis (any statuses of the LP's
  // dimensions, for example without a single basic variable) is a start
  // the engine's factor completes
  if (basis.col_status.size() != size_t(lp.num_col_) ||
      basis.row_status.size() != size_t(lp.num_row_))
    return BeersStatus::kError;
  LpBasis start;
  toLpBasis(basis, start);
  start.valid = true;
  // The engine's factor completes a short basis by logicals and replaces
  // the columns of a singular one; an exact basis must factor as it is.
  if (!ds_->installBasis(start, beers::lp::WeightMode::kExactIfSmall)) {
    state_ok_ = false;
    return BeersStatus::kError;
  }
  ++counts_.repairs;
  lpRouteTallySeamRepair();
  {
    // The install's factor build, booked on the build clock: the entries
    // of the basis matrix (the engine counts no build work of its own)
    const std::vector<int32_t>& head = ds_->basicHeader();
    double entries = 0;
    if (lp.a_matrix_.isColwise())
      for (const int32_t v : head)
      entries += v < int32_t(lp.num_col_)
                     ? double(lp.a_matrix_.start_[size_t(v) + 1] -
                              lp.a_matrix_.start_[size_t(v)])
                     : 1.0;
    build_ticks_ += entries;
  }
  dirty_.clear();
  // The installed state has the bounds and costs of the load: the next
  // solve compares them all with the LP.
  log_complete_ = false;
  state_ok_ = true;
  basis_replaced_ = false;
  if (repair) {
    engineBasis(basis);
    basis.valid = true;
    basis.alien = false;
    basis.useful = true;
  } else if (!basisIsEngineState(basis)) {
    // An exact basis the factor had to repair is not the basis asked for
    state_ok_ = false;
    return BeersStatus::kError;
  }
  return BeersStatus::kOk;
}

bool BeersSimplex::ownInvert() const {
  // A factor of the presolved LP (foreign) is never served for the
  // object's incumbent LP
  return ds_ && !stale_ && !foreign_ && state_ok_ && ds_->hasState();
}

bool BeersSimplex::hasInvert() const {
  // The routes' live state, while they hold one
  bool has = false;
  if (routes_ && routes_->hasFactorization(has)) return has;
  return ownInvert();
}

const BeersInt* BeersSimplex::basicIndex() const {
  if (routes_ && routes_->hasLive())
    return reinterpret_cast<const BeersInt*>(routes_->basicHeader());
  if (!ownInvert()) return nullptr;
  const std::vector<int32_t>& head = ds_->basicHeader();
  basic_index_.assign(head.begin(), head.end());
  return basic_index_.data();
}

bool BeersSimplex::isNonbasic(const BeersInt var) const {
  if (routes_ && routes_->hasLive()) {
    const BeersInt n = lp_->num_col_;
    return (var < n ? routes_->colBasisStatus(LpIndex(var))
                    : routes_->rowBasisStatus(LpIndex(var - n))) !=
           LpBasisStatus::kBasic;
  }
  if (!ownInvert()) return false;
  return ds_->state().status[size_t(var)] != beers::lp::kVarBasic;
}

void BeersSimplex::basisSolve(const BeersLp& lp, HVector& vector,
                              const bool transpose) {
  const BeersInt m = lp.num_row_;
  std::vector<double> rhs(static_cast<size_t>(m)), out(static_cast<size_t>(m), 0.0);
  for (BeersInt i = 0; i < m; ++i) rhs[size_t(i)] = vector.array[size_t(i)];
  vector.clear();
  if (!ownInvert()) return;
  // The object's basis matrix has the logical column +e_i, the engine's
  // -e_i: B = B_engine D with D = -1 at the positions of basic logicals.
  const std::vector<int32_t>& head = ds_->basicHeader();
  const int n = ds_->numCol();
  if (transpose)
    for (BeersInt r = 0; r < m; ++r)
      if (head[size_t(r)] >= n) rhs[size_t(r)] = -rhs[size_t(r)];
  if (!ds_->basisSolve(rhs.data(), out.data(), transpose)) return;
  if (!transpose)
    for (BeersInt r = 0; r < m; ++r)
      if (head[size_t(r)] >= n) out[size_t(r)] = -out[size_t(r)];
  for (BeersInt i = 0; i < m; ++i)
    if (out[size_t(i)] != 0) {
      vector.array[size_t(i)] = out[size_t(i)];
      vector.index[size_t(vector.count++)] = i;
    }
}

void BeersSimplex::basisInverseRow(const BeersLp& lp, const BeersInt row,
                                   const double value, HVector& row_ep) {
  const BeersInt m = lp.num_row_;
  row_ep.clear();
  if (routes_ && routes_->hasLive()) {
    // The live state's row of B^-1, in the object's convention (a member
    // scratch: its dense array is set up once per dimension)
    LpSparseVector& out = inverse_row_scratch_;
    LpReturn status = LpReturn::kOk;
    routes_->basisInverseRow(LpIndex(row), out, status);
    if (status != LpReturn::kOk) return;
    for (LpIndex k = 0; k < out.count; ++k) {
      const LpIndex i = out.index[size_t(k)];
      row_ep.array[size_t(i)] = value * out.array[size_t(i)];
      row_ep.index[size_t(row_ep.count++)] = BeersInt(i);
    }
    return;
  }
  if (!ownInvert() || row < 0 || row >= m) return;
  std::vector<double> out(size_t(m), 0);
  if (!ds_->basisInverseRow(int(row), out.data())) return;
  const double sign =
      ds_->basicHeader()[size_t(row)] >= ds_->numCol() ? -value : value;
  for (BeersInt i = 0; i < m; ++i)
    if (out[size_t(i)] != 0) {
      row_ep.array[size_t(i)] = sign * out[size_t(i)];
      row_ep.index[size_t(row_ep.count++)] = i;
    }
}

BeersRayRecord& BeersSimplex::dualRayRecord() {
  // The routes' answer: their Farkas multipliers w (the object's dual ray
  // is -w), read now; the record only marks that there is one
  if (routes_) {
    bool has_ray = false;
    if (routes_->getFarkasRay(has_ray, route_ray_)) {
      dual_ray_.clear();
      if (has_ray) {
        dual_ray_.index = 0;
        dual_ray_.sign = 1;
      }
      route_ray_held_ = has_ray;
      return dual_ray_;
    }
  }
  route_ray_held_ = false;
  return dual_ray_;
}

void BeersSimplex::dualRaySparse(const BeersLp& lp, HVector& row_ep) {
  const BeersInt m = lp.num_row_;
  row_ep.clear();
  if (route_ray_held_) {
    // In the order the engine listed the multipliers
    for (LpIndex k = 0; k < route_ray_.count; ++k) {
      const LpIndex i = route_ray_.index[size_t(k)];
      row_ep.array[size_t(i)] = -route_ray_.array[size_t(i)];
      row_ep.index[size_t(row_ep.count++)] = BeersInt(i);
    }
    return;
  }
  if (dual_ray_.value.size() != size_t(m)) return;
  for (BeersInt i = 0; i < m; ++i)
    if (dual_ray_.value[size_t(i)] != 0) {
      row_ep.array[size_t(i)] = dual_ray_.value[size_t(i)];
      row_ep.index[size_t(row_ep.count++)] = i;
    }
}

double BeersSimplex::basisCondition(const BeersLp& lp, const bool exact,
                                    const bool /*report*/) const {
  // The routes' live factor, while they hold one (as hasInvert)
  bool routes_factor = false;
  if (routes_ && routes_->hasFactorization(routes_factor))
    return routes_factor ? routesBasisCondition(lp) : kBeersInf;
  if (!ownInvert()) return kBeersInf;
  beers::lp::DualSimplex& ds = *ds_;
  const int m = int(lp.num_row_), n = int(lp.num_col_);
  if (m == 0) return 1;
  const std::vector<int32_t>& head = ds.basicHeader();
  // ||B||_1 of the object's basis matrix (logical columns +e_i)
  double norm_b = 0;
  for (int r = 0; r < m; ++r) {
    const int v = head[size_t(r)];
    double c_norm = 0;
    if (v < n)
      for (BeersInt e = lp.a_matrix_.start_[v]; e < lp.a_matrix_.start_[v + 1];
           ++e)
        c_norm += std::fabs(lp.a_matrix_.value_[size_t(e)]);
    else
      c_norm = 1;
    norm_b = std::max(norm_b, c_norm);
  }
  const size_t dim = static_cast<size_t>(m);
  std::vector<double> x(dim), y(dim), z(dim), w(dim);
  if (exact) {
    // ||B^-1||_1: the largest column sum (signs do not matter)
    double norm_binv = 0;
    for (int r = 0; r < m; ++r) {
      std::fill(x.begin(), x.end(), 0.0);
      x[size_t(r)] = 1;
      if (!ds.basisSolve(x.data(), y.data(), false)) return kBeersInf;
      double c_norm = 0;
      for (int i = 0; i < m; ++i) c_norm += std::fabs(y[size_t(i)]);
      norm_binv = std::max(norm_binv, c_norm);
    }
    return norm_binv * norm_b;
  }
  // Hager's estimate of ||B^-1||_1, as the built-in computes it
  std::fill(x.begin(), x.end(), 1.0 / m);
  double norm_binv = 0;
  for (int pass = 1; pass <= 5; ++pass) {
    if (!ds.basisSolve(x.data(), y.data(), false)) return kBeersInf;
    for (int r = 0; r < m; ++r)
      w[size_t(r)] = y[size_t(r)] > 0 ? 1.0 : y[size_t(r)] < 0 ? -1.0 : 0.0;
    if (!ds.basisSolve(w.data(), z.data(), true)) return kBeersInf;
    double norm_z = 0, ztx = 0;
    int argmax = 0;
    norm_binv = 0;
    for (int r = 0; r < m; ++r) {
      const double a = std::fabs(z[size_t(r)]);
      if (a > norm_z) {
        norm_z = a;
        argmax = r;
      }
      ztx += z[size_t(r)] * x[size_t(r)];
      norm_binv += std::fabs(y[size_t(r)]);
    }
    if (norm_z <= ztx) break;
    std::fill(x.begin(), x.end(), 0.0);
    x[size_t(argmax)] = 1;
  }
  return norm_binv * norm_b;
}

void BeersSimplex::clearRayRecords() {
  dual_ray_.clear();
  primal_ray_.clear();
}

bool BeersSimplex::hasIterateToGet() const {
  return (routes_ && routes_->hintedIterateSaved()) || has_saved_;
}

void BeersSimplex::putIterate() {
  // The routes keep their live state as the saved one
  if (routes_) {
    syncTolerances();
    if (routes_->saveIterate()) return;
  }
  if (!ownInvert()) return;
  if (!saved_) saved_.reset(new beers::lp::Checkpoint);
  ds_->checkpoint(*saved_);
  ds_->getBasis(saved_basis_);
  saved_generation_ = ds_->generation();
  has_saved_ = true;
}

BeersStatus BeersSimplex::getIterate(BeersLp& lp, BeersBasis& basis) {
  if (routes_) {
    syncTolerances();
    const bool restored = routes_->restoreIterate();
    syncObject();
    // The saved state is live again: the object's basis is its (pending)
    if (restored) return BeersStatus::kOk;
  }
  if (!has_saved_) return BeersStatus::kError;
  const bool same_lp = ds_ && !stale_ && !foreign_ && loaded_lp_ == &lp &&
                       ds_->generation() == saved_generation_;
  if (same_lp && ds_->activate(*saved_)) {
    state_ok_ = true;
    basis_replaced_ = false;
    dirty_.clear();
    // Bounds and costs may have been edited since the iterate was put:
    // the next solve compares them all with the state.
    log_complete_ = false;
    engineBasis(basis);
  } else {
    state_ok_ = false;
    fromLpBasis(saved_basis_, basis);
  }
  basis.valid = true;
  basis.alien = false;
  basis.useful = true;
  basis.was_alien = false;
  basis.debug_origin_name = "Beers LP simplex iterate";
  return BeersStatus::kOk;
}

void BeersSimplex::reportStats(FILE* file) const {
  if (file) stats_.report(file, "Beers LP engine");
}

bool BeersSimplex::retainedDataOk(const BeersLp& /*lp*/) const { return true; }

bool BeersSimplex::factorRowCompatible(const BeersInt num_row) const {
  // The routes' workspace follows the LP's rows itself
  return !ownInvert() || ds_->numRow() == int(num_row);
}


// The presolve component of the cold route's reduction (reduceModel), with
// the options and the clock it ran with.
struct BeersSimplex::Reduction {
  PresolveComponent component;
  BeersOptions options;
  BeersTimer timer;
};

// The routes' host: the object's incumbent LP (views without copies), its
// options, the basis store (storeBasis), the LP presolve as a service and
// the caller's work clock.
class BeersSimplex::Host final : public BeersLpRouteHost {
 public:
  explicit Host(BeersSimplex& simplex) : s_(simplex) {}

  LpIndex numCols() const override { return LpIndex(lp().num_col_); }
  LpIndex numRows() const override { return LpIndex(lp().num_row_); }
  LpSense objectiveSense() const override {
    return lp().sense_ == ObjSense::kMaximize ? LpSense::kMaximize
                                              : LpSense::kMinimize;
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
    lpModelOf(lp(), model);
    return LpReturn::kOk;
  }
  LpSolveDefaults solveDefaults() const override {
    const BeersOptions& options = *s_.options_;
    LpSolveDefaults defaults;
    defaults.primal_feasibility_tolerance =
        options.primal_feasibility_tolerance;
    defaults.dual_feasibility_tolerance = options.dual_feasibility_tolerance;
    defaults.iteration_limit =
        options.simplex_iteration_limit >= kBeersIInf
            ? kLpCountInf
            : static_cast<LpCount>(options.simplex_iteration_limit);
    defaults.time_limit = options.time_limit;
    defaults.small_matrix_value = options.small_matrix_value;
    defaults.presolve =
        options.presolve == kBeersOffString ? LpToggle::kOff : LpToggle::kOn;
    defaults.random_seed = static_cast<int>(options.random_seed);
    return defaults;
  }
  LpMethod resolvedMethod(LpMethod method) const override {
    const BeersOptions& options = *s_.options_;
    // The option that overrides any method choice (centring), then the
    // request's, then the one solver / simplex_strategy select.
    if (options.run_centring) return LpMethod::kBarrier;
    if (method != LpMethod::kDefault) return method;
    const std::string& solver = options.solver;
    if (solver == kSimplexString || solver == kBeersChooseString)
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
    return s_.beers_->simplexCrossedBounds() || s_.callback_required_;
  }
  int nativeStatusCode(LpStatus status) const override {
    switch (status) {
      case LpStatus::kOptimal:
        return static_cast<int>(BeersModelStatus::kOptimal);
      case LpStatus::kInfeasible:
        return static_cast<int>(BeersModelStatus::kInfeasible);
      case LpStatus::kUnbounded:
        return static_cast<int>(BeersModelStatus::kUnbounded);
      case LpStatus::kObjectiveCutoff:
        return static_cast<int>(BeersModelStatus::kObjectiveBound);
      case LpStatus::kIterationLimit:
        return static_cast<int>(BeersModelStatus::kIterationLimit);
      case LpStatus::kTimeLimit:
        return static_cast<int>(BeersModelStatus::kTimeLimit);
      case LpStatus::kInterrupted:
        return static_cast<int>(BeersModelStatus::kInterrupt);
      case LpStatus::kError:
        return static_cast<int>(BeersModelStatus::kSolveError);
      default:
        return -1;
    }
  }
  // The payload kind of the object's own bases, as the adapter's.
  BeersLpSource kind() const override { return BeersLpSource::kDefault; }
  bool basisValid() const override { return s_.storeBasis().valid; }
  LpReturn getBasis(LpBasis& basis) const override {
    beers_simplex_detail::fromBeersBasis(s_.storeBasis(), basis);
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
    s_.beers_->clearSolver();
    s_.keep_retained_ = false;
    // The store is the object's cleared basis; nothing is pending
    s_.routes_hold_basis_ = false;
    s_.routes_pending_ = 0;
  }
  double effort() const override {
    const BeersSimplexRequest* r = s_.request_;
    if (r && r->work_clock) return r->work_clock(r->work_clock_data);
    return s_.cumulativeSyntheticTick();
  }
  void chargeEngine(double effort) override { s_.route_ticks_ += effort; }

 private:
  const BeersLp& lp() const { return *s_.lp_; }
  BeersSimplex& s_;
};

// The per-row and per-column term of a presolve run's work
// (Beers::runPresolve), as the adapter books its reductions.
static const double kBeersReductionWorkPerRowCol = 4.0;

LpReturn BeersSimplex::Host::reduceModel(double time_limit,
                                         LpReduction& reduction) {
  reduction = LpReduction();
  reduction.decided = LpStatus::kError;
  s_.reduction_.reset();
  const BeersLp& lp = this->lp();
  bool integral = false;
  for (const BeersVarType t : lp.integrality_)
    if (t != BeersVarType::kContinuous) integral = true;
  // An LP whose rows have no nonzeros is not reduced: presolve expects a
  // matrix with entries when the LP has rows (the solver object's own run
  // never presolves such an LP), and the engine solves it directly.
  if (lp.num_col_ <= 0 || lp.num_row_ <= 0 || !lp.a_matrix_.isColwise() ||
      lp.a_matrix_.numNz() == 0 || integral ||
      s_.beers_->simplexCrossedBounds() ||
      s_.beers_->getModel().needsMods(s_.options_->infinite_cost))
    return LpReturn::kError;
  if (time_limit <= 0) {
    reduction.decided = LpStatus::kTimeLimit;
    return LpReturn::kOk;
  }
  std::unique_ptr<Reduction> r(new Reduction);
  // The options of a solve with LP presolve on; the time limit counts on
  // the component's own clock.
  r->options = *s_.options_;
  r->options.presolve = kBeersOnString;
  r->options.output_flag = false;
  r->options.time_limit = time_limit < kLpInf ? time_limit : kBeersInf;
  r->timer.start();
  r->component.init(lp, r->timer);
  r->component.options_ = &r->options;
  const BeersPresolveStatus status = r->component.run();
  // The reduction's work goes to the object's presolve work, which the
  // clocks that count presolve work read (as for the object's own
  // presolve); the routes charge none of it themselves.
  // Reported in the caller's effort units (the clock's increase), booked
  const double effort_before = effort();
  *s_.presolve_work_ +=
      double(lp.a_matrix_.numNz()) +
      kBeersReductionWorkPerRowCol * double(lp.num_row_ + lp.num_col_) +
      r->component.matrix_edits;
  reduction.work = effort() - effort_before;
  reduction.booked = true;
  switch (status) {
    case BeersPresolveStatus::kInfeasible:
      reduction.decided = LpStatus::kInfeasible;
      return LpReturn::kOk;
    case BeersPresolveStatus::kUnboundedOrInfeasible:
      reduction.decided = LpStatus::kUnboundedOrInfeasible;
      return LpReturn::kOk;
    case BeersPresolveStatus::kTimeout:
      reduction.decided = LpStatus::kTimeLimit;
      return LpReturn::kOk;
    case BeersPresolveStatus::kNotReduced:
    case BeersPresolveStatus::kReduced:
    case BeersPresolveStatus::kReducedToEmpty:
      break;
    default:
      return LpReturn::kError;
  }
  BeersLp& reduced = r->component.getReducedProblem();
  if (status == BeersPresolveStatus::kReducedToEmpty) {
    reduced.clear();
    reduced.offset_ = 0;
  }
  // As Beers::runPresolve leaves it: no scaling, no integrality vector.
  reduced.clearScale();
  reduced.integrality_.clear();
  reduced.setMatrixDimensions();
  reduced.ensureColwise();
  // The reduced LP is a minimisation (presolve negates a maximisation's
  // costs and offset).
  if (reduced.sense_ != ObjSense::kMinimize) return LpReturn::kError;
  lpModelOf(reduced, reduction.model);
  reduction.changed = status != BeersPresolveStatus::kNotReduced;
  reduction.decided = LpStatus::kNotSolved;
  s_.reduction_ = std::move(r);
  return LpReturn::kOk;
}

LpReturn BeersSimplex::Host::expandReduced(
    const LpBasis& reduced_basis, const std::vector<double>& col_value_reduced,
    const std::vector<double>& col_dual_reduced,
    const std::vector<double>& row_dual_reduced, LpBasis& basis,
    std::vector<double>& col_value) {
  basis.clear();
  col_value.clear();
  if (!s_.reduction_) return LpReturn::kError;
  PresolveComponentData& data = s_.reduction_->component.data_;
  const BeersLp& reduced = data.reduced_lp_;
  const BeersLp& lp = this->lp();
  const size_t num_col = size_t(reduced.num_col_);
  const size_t num_row = size_t(reduced.num_row_);
  if (col_value_reduced.size() != num_col ||
      col_dual_reduced.size() != num_col ||
      row_dual_reduced.size() != num_row || !reduced_basis.valid ||
      reduced_basis.col_status.size() != num_col ||
      reduced_basis.row_status.size() != num_row)
    return LpReturn::kError;
  BeersSolution& solution = data.recovered_solution_;
  solution.clear();
  solution.col_value = col_value_reduced;
  solution.col_dual = col_dual_reduced;
  solution.row_dual = row_dual_reduced;
  // The postsolve stack recomputes the activities it needs.
  solution.row_value.assign(num_row, 0.0);
  solution.value_valid = true;
  solution.dual_valid = true;
  BeersBasis& native = data.recovered_basis_;
  beers_simplex_detail::toBeersBasis(reduced_basis, native);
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
  beers_simplex_detail::fromBeersBasis(native, basis);
  basis.valid = true;
  basis.exact = isBasisConsistent(lp, native);
  col_value = solution.col_value;
  return LpReturn::kOk;
}

// ---- Binding, class, settings ---------------------------------------------------

void BeersSimplex::bind(const BeersSimplexObject& object) {
  beers_ = &object.beers;
  lp_ = &object.lp;
  options_ = &object.options;
  model_status_ = &object.model_status;
  solution_ = &object.solution;
  basis_ = &object.basis;
  pending_ = &object.pending_parts;
  presolve_work_ = &object.presolve_work;
}

void BeersSimplex::setClass(const BeersSimplexClass& cls) {
  class_ = cls;
  if (!beers_) return;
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
    seen_primal_tolerance_ = options_->primal_feasibility_tolerance;
    seen_dual_tolerance_ = options_->dual_feasibility_tolerance;
  } else if (!routes_->nodeLpEnabled()) {
    routes_->enableNodeLp(true);
    routes_->enableCleanup(true);
  }
  const bool cleanup = (cls.lanes & kBeersSimplexLaneCleanup) != 0;
  if (cleanup != routes_->cleanupEnabled()) routes_->enableCleanup(cleanup);
  if (cls.class_id >= 0) routes_->setAuxiliaryClass(LpRouteClass(cls.class_id));
  routes_->setReportLevel(cls.nesting_level);
}

bool BeersSimplex::takesHints(const uint32_t hints) const {
  return routes_ && routes_->routesHints(hints);
}

void BeersSimplex::syncTolerances() {
  if (!routes_) return;
  const double primal = options_->primal_feasibility_tolerance;
  const double dual = options_->dual_feasibility_tolerance;
  if (primal == seen_primal_tolerance_ && dual == seen_dual_tolerance_)
    return;
  routes_->noteTolerances(seen_primal_tolerance_, primal, seen_dual_tolerance_,
                          dual);
  seen_primal_tolerance_ = primal;
  seen_dual_tolerance_ = dual;
}

// ---- The object's parts and the routes' state -------------------------------

void BeersSimplex::syncObject() {
  if (!routes_) return;
  // Parts the object exported or dropped meanwhile are its own
  routes_pending_ &= *pending_;
  const bool hold = routes_->holdsBasis();
  if (hold) {
    if (!routes_hold_basis_) {
      // The object's basis is the host's store until now: kept apart
      if (*pending_ & kBeersSimplexPartBasis) {
        exportParts(kBeersSimplexPartBasis, *solution_, *basis_);
        *pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
      }
      store_ = *basis_;
      routes_hold_basis_ = true;
    }
    // While held, the object's copy only needs the LP's dimensions (the
    // object's edits apply to it; its content is exported before a read)
    basis_->col_status.resize(size_t(lp_->num_col_), BeersBasisStatus::kLower);
    basis_->row_status.resize(size_t(lp_->num_row_), BeersBasisStatus::kBasic);
    basis_->valid = true;
    basis_->alien = false;
    basis_->useful = true;
    basis_->was_alien = false;
    // (compared first: syncObject follows every hook and answer)
    static const std::string kRoutesOrigin = "Beers LP routes";
    if (basis_->debug_origin_name != kRoutesOrigin)
      basis_->debug_origin_name = kRoutesOrigin;
    routes_pending_ |= kBeersSimplexPartBasis;
  } else if (routes_hold_basis_) {
    // The routes let go: the host's store is the object's basis again
    routes_pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    *pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    *basis_ = store_;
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
      *pending_ &= static_cast<uint8_t>(~v.part);
      if (v.part == kBeersSimplexPartPrimal)
        solution_->value_valid = false;
      else
        solution_->dual_valid = false;
      *model_status_ = BeersModelStatus::kNotset;
      std::vector<double>& col =
          v.part == kBeersSimplexPartPrimal ? solution_->col_value
                                            : solution_->col_dual;
      std::vector<double>& row =
          v.part == kBeersSimplexPartPrimal ? solution_->row_value
                                            : solution_->row_dual;
      col.resize(size_t(lp_->num_col_), 0.0);
      row.resize(size_t(lp_->num_row_), 0.0);
    }
  }
  if (flags.primal_answered) solution_->value_valid = flags.primal_valid;
  if (flags.dual_answered) solution_->dual_valid = flags.dual_valid;
  // The routes' answer is no longer current: the object's solve state
  // reads as after an edit
  if (flags.stale) *model_status_ = BeersModelStatus::kNotset;
  // Written last (exportParts may run inside a callback meanwhile)
  *pending_ |= routes_pending_;
}

LpReturn BeersSimplex::setStoreBasis(const LpBasis& basis) {
  // Superseded by the object's own write (a basis set from outside)
  if (store_writes_void_) return LpReturn::kOk;
  const BeersLp& lp = *lp_;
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
  BeersBasis install;
  beers_simplex_detail::toBeersBasis(basis, install);
  if (install.alien) {
    // As the object installs an alien basis: completed and repaired by
    // the engine's factor
    install.was_alien = true;
    if (installBasis(lp, *options_, install) != BeersStatus::kOk)
      return LpReturn::kError;
  } else if (!isBasisConsistent(lp, install)) {
    return LpReturn::kError;
  }
  install.valid = true;
  install.useful = true;
  install.alien = false;
  install.debug_origin_name = "Beers LP store";
  // What the object's onNewBasis tells this implementation
  basis_replaced_ = true;
  clearRayRecords();
  if (routes_hold_basis_) {
    store_ = std::move(install);
  } else {
    // The object's basis is the store: a pending basis is replaced
    if (*pending_ & kBeersSimplexPartBasis)
      *pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    *basis_ = std::move(install);
  }
  return LpReturn::kOk;
}

void BeersSimplex::storeBoundEdit(const BeersIndexCollection& changed,
                                  const bool cols) {
  if (!routes_hold_basis_ || !store_.valid) return;
  beers_simplex_detail::nonbasicStatusRule(*lp_, changed, cols, store_);
}

void beers_simplex_detail::nonbasicStatusRule(
    const BeersLp& lp, const BeersIndexCollection& changed, const bool cols,
    BeersBasis& basis) {
  // The object's nonbasic status rule (Beers::setNonbasicStatusInterface)
  const std::vector<double>& lower = cols ? lp.col_lower_ : lp.row_lower_;
  const std::vector<double>& upper = cols ? lp.col_upper_ : lp.row_upper_;
  std::vector<BeersBasisStatus>& status =
      cols ? basis.col_status : basis.row_status;
  const BeersInt dim = cols ? lp.num_col_ : lp.num_row_;
  if (BeersInt(status.size()) != dim) return;
  BeersInt from_k, to_k;
  limits(changed, from_k, to_k);
  BeersInt set_from_ix, set_to_ix, ignore_from_ix, ignore_to_ix = -1;
  BeersInt current_set_entry = 0;
  for (BeersInt k = from_k; k <= to_k; k++) {
    updateOutInIndex(changed, set_from_ix, set_to_ix, ignore_from_ix,
                     ignore_to_ix, current_set_entry);
    for (BeersInt i = set_from_ix; i <= set_to_ix; i++) {
      if (status[i] == BeersBasisStatus::kBasic) continue;
      const double lo = lower[i], up = upper[i];
      BeersBasisStatus st = status[i];
      if (lo == up) {
        if (st == BeersBasisStatus::kNonbasic) st = BeersBasisStatus::kLower;
      } else if (!beers_isInfinity(-lo)) {
        if (!beers_isInfinity(up)) {
          if (st == BeersBasisStatus::kNonbasic)
            st = std::fabs(lo) < std::fabs(up) ? BeersBasisStatus::kLower
                                               : BeersBasisStatus::kUpper;
        } else {
          st = BeersBasisStatus::kLower;
        }
      } else if (!beers_isInfinity(up)) {
        st = BeersBasisStatus::kUpper;
      } else {
        st = BeersBasisStatus::kZero;
      }
      status[i] = st;
    }
    if (ignore_to_ix >= dim - 1) break;
  }
}

void BeersSimplex::heldBoundEdit(const BeersIndexCollection& changed,
                                 const bool cols) {
  // A basis the direct path holds back takes the object's rule for the
  // new bounds, as the object's own basis would (it leaves a pending basis
  // to this implementation)
  if (!pending_ || !(*pending_ & kBeersSimplexPartBasis) ||
      (routes_pending_ & kBeersSimplexPartBasis) || !held_basis_.valid)
    return;
  beers_simplex_detail::nonbasicStatusRule(*lp_, changed, cols, held_basis_);
}


// ---- Solves -------------------------------------------------------------------

void BeersSimplex::writeRouteAnswer(const BeersLpRoutes::Outcome outcome,
                                    const LpSolveResult& result,
                                    BeersSimplexResolveState& state) {
  BeersInfo& info = state.info;
  info.invalidate();
  state.model_status = beers_simplex_detail::modelStatusOfRoute(result.status);
  info.objective_function_value = result.objective;
  info.simplex_iteration_count =
      BeersInt(std::max<LpCount>(0, result.simplex_iterations));
  info.ipm_iteration_count = BeersInt(std::max<LpCount>(0, result.ipm_iterations));
  info.crossover_iteration_count =
      BeersInt(std::max<LpCount>(0, result.crossover_iterations));
  info.primal_solution_status = BeersInt(result.primal_status);
  info.dual_solution_status = BeersInt(result.dual_status);
  info.basis_validity =
      result.basis_valid ? kBasisValidityValid : kBasisValidityInvalid;
  info.max_primal_infeasibility = result.max_primal_infeasibility;
  info.max_dual_infeasibility = result.max_dual_infeasibility;
  info.valid = true;
  note_.path = outcome == BeersLpRoutes::Outcome::kAnswered
                   ? BeersSimplexAnswerNote::kOwn
                   : BeersSimplexAnswerNote::kUnanswered;
  note_.work_stop = result.status == LpStatus::kWorkLimit;
  note_.max_step_work = result.max_step_work;
  syncObject();
  state.answered_directly = true;
}

BeersStatus BeersSimplex::ownResolve(BeersSimplexResolveState& state,
                                     const BeersSimplexRequest& request) {
  syncTolerances();
  clearRayRecords();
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
  if (caller.work_stop < kBeersInf) routed.work_deadline = caller.work_stop;
  struct Scope {
    BeersSimplex& s;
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
    ++counts_.routed;
    writeRouteAnswer(outcome, result, state);
    if (outcome != BeersLpRoutes::Outcome::kAnswered)
      return BeersStatus::kWarning;
    // (the object's bookkeeping may have marked the answer stale)
    return state.model_status ==
                   beers_simplex_detail::modelStatusOfRoute(result.status)
               ? beers_simplex_detail::callStatusOfRoute(result.status)
               : beersStatusFromBeersModelStatus(state.model_status);
  }
  if (timer_started) state.timer.stop();
  // Not the routes': they let go of their state (abandon), so the object's
  // basis is the store again, and the object's own solve answers.
  syncObject();
  ++counts_.route_passes;
  return hostSolve(state, request, host_solve);
}

BeersStatus BeersSimplex::hostSolve(BeersSimplexResolveState& state,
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
      return BeersStatus::kError;
    }
    set_up.begun = true;
  }
  // A cold start: the object's solver state goes, the routes keep theirs
  if (state.caller_request.start == BeersSimplexStart::kCold) {
    keep_retained_ = true;
    state.beers.clearSolver();
    keep_retained_ = false;
  }
  BeersStatus status;
  // (the object made no path decision for a request whose hints the
  // routes take; directSimplexPathAdmissible implies the own path's)
  if (state.beers.directSimplexPathAdmissible(request.entry)) {
    // The wall the routes spent comes off the request's time limit (the
    // skeleton's limit is the option the caller's set-up wrote: before the
    // call, on the run clock that ran during the routes (ownResolve), or
    // now, from the time left after the routes)
    BeersSimplexRequest left = request;
    if (left.time_limit < kBeersInf) {
      LpSolveRequest routed;
      routed.time_limit = left.time_limit;
      left.time_limit = BeersLpRoutes::hostTimeLimit(routed, host_solve);
    }
    status = directResolve(state, left);
  } else {
    ++counts_.skeleton;
    status = request.entry == BeersSimplexEntry::kRun ? state.beers.run()
                                                      : state.beers.optimizeLp();
  }
  const double seconds = std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - start)
                             .count();
  LpSolveResult result;
  result.simplex_iterations =
      status == BeersStatus::kError ? -1 : state.info.simplex_iteration_count;
  routes_->afterHostSolve(host_solve, result, seconds);
  syncObject();
  return status;
}

// ---- Reads of the routes' answer ------------------------------------------------

const std::vector<double>* BeersSimplex::answerVector(const int which) const {
  const uint8_t part = which == 0 || which == 2 ? kBeersSimplexPartPrimal
                                                : kBeersSimplexPartDual;
  if (routes_ && (routes_pending_ & part)) return routes_->vector(which);
  switch (which) {
    case 0:
      return &held_solution_.col_value;
    case 1:
      return &held_solution_.col_dual;
    case 2:
      return &held_solution_.row_value;
    default:
      return &held_solution_.row_dual;
  }
}

std::vector<double>* BeersSimplex::mutableAnswerVector(const int which) {
  // The routes' live vector itself (copy before mutate on a shared state),
  // as the readers of answerVector hold it
  const uint8_t part = which == 0 || which == 2 ? kBeersSimplexPartPrimal
                                                : kBeersSimplexPartDual;
  if (!routes_ || !(routes_pending_ & part) || (which != 0 && which != 1))
    return nullptr;
  return routes_->mutableVector(which);
}

bool BeersSimplex::answerObjective(double& value) const {
  return routes_ && routes_->objectiveValue(value);
}

bool BeersSimplex::basisTag(BeersSimplexStartTag& tag, bool& held) {
  if (!routes_) return false;
  BeersLpSource kind = BeersLpSource::kNone;
  int64_t tags[2] = {-1, -1};
  if (routes_->heldBasisTag(kind, tags)) {
    held = true;
  } else {
    // The store: the routes' tag while it is the basis they handed over
    LpBasis basis;
    beers_simplex_detail::fromBeersBasis(*basis_, basis);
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

void BeersSimplex::beginBasisOffer(const BeersSimplexStartTag& tag,
                                   const BeersBasis& basis) {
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

void BeersSimplex::endBasisOffer() {
  offered_tag_ = BeersSimplexStartTag();
  basis_offered_ = false;
  basis_taken_ = false;
  if (routes_) syncObject();
}

bool BeersSimplex::readOwnBasis(void* out, const bool handed_out) {
  // Only where the object would export the routes' basis: its basis is
  // pending with the routes, which still hold one
  if (!routes_ || !routes_hold_basis_ ||
      !(routes_pending_ & kBeersSimplexPartBasis) || !routes_->holdsBasis())
    return false;
  LpBasis& basis = *static_cast<LpBasis*>(out);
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

bool BeersSimplex::ownBasisStatus(const BeersInt var,
                                  BeersBasisStatus& status) const {
  // Where the export would write the live node state's statuses
  if (!routes_ || !routes_hold_basis_ ||
      !(routes_pending_ & kBeersSimplexPartBasis) || !routes_->liveHoldsBasis())
    return false;
  const BeersInt num_col = lp_->num_col_;
  status = static_cast<BeersBasisStatus>(
      var < num_col ? routes_->colBasisStatus(var)
                    : routes_->rowBasisStatus(var - num_col));
  return true;
}

bool BeersSimplex::ownBasisBasic(const BeersInt var, bool& basic) const {
  // Where ownBasisStatus reads the live node state's statuses
  if (!routes_ || !routes_hold_basis_ ||
      !(routes_pending_ & kBeersSimplexPartBasis) || !routes_->liveHoldsBasis())
    return false;
  const BeersInt num_col = lp_->num_col_;
  basic = var < num_col ? routes_->colIsBasic(LpIndex(var))
                        : routes_->rowIsBasic(LpIndex(var - num_col));
  return true;
}

bool BeersSimplex::beginOwnBasisOffer(const void* in, BeersBasis& converted,
                                      bool& consistent) {
  const LpBasis& basis = *static_cast<const LpBasis*>(in);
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
    const BeersLp& lp = *lp_;
    consistent = basis.col_status.size() == size_t(lp.num_col_) &&
                 basis.row_status.size() == size_t(lp.num_row_);
    if (consistent) {
      BeersInt num_basic = 0;
      for (const LpBasisStatus st : basis.col_status)
        num_basic += st == LpBasisStatus::kBasic;
      for (const LpBasisStatus st : basis.row_status)
        num_basic += st == LpBasisStatus::kBasic;
      consistent = num_basic == lp.num_row_;
    }
    return true;
  }
  beers_simplex_detail::toBeersBasis(basis, converted);
  return false;
}

bool BeersSimplex::offerBasisToRoutes(const BeersBasis& basis) {
  LpBasis& offered = offered_;
  beers_simplex_detail::fromBeersBasis(basis, offered);
  if (offered_tag_.kind != 0) {
    offered.payload_source = BeersLpSource(offered_tag_.kind);
    offered.payload_tags[0] = offered_tag_.tags[0];
    offered.payload_tags[1] = offered_tag_.tags[1];
  }
  return offerToRoutes(offered);
}

bool BeersSimplex::offerToRoutes(const LpBasis& offered) {
  // The store as it is before this basis: taken, the routes hold the
  // basis and the store stays the object's present basis
  if (!routes_hold_basis_) {
    if (*pending_ & kBeersSimplexPartBasis) {
      exportParts(kBeersSimplexPartBasis, *solution_, *basis_);
      *pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    }
    store_ = *basis_;
  }
  routes_hold_basis_ = true;
  const bool taken = routes_->setBasis(offered);
  basis_offered_ = true;
  if (!taken) {
    // The routes handed their state over (into store_): it is the object's
    // basis until the object installs the new one
    routes_pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    *pending_ &= static_cast<uint8_t>(~kBeersSimplexPartBasis);
    *basis_ = store_;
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

void BeersSimplex::keepStart(BeersSimplexStartTag& tag) {
  if (!routes_) return;
  syncTolerances();
  beers_simplex_detail::HolderScope scope(tag);
  routes_->keepStart(scope.tag);
}

void BeersSimplex::releaseStart(const BeersSimplexStartTag& tag) {
  if (!routes_) return;
  syncTolerances();
  beers_simplex_detail::HolderScope scope(tag);
  routes_->releaseStart(scope.tag);
}

void BeersSimplex::preferStart(const BeersSimplexStartTag& tag) {
  if (!routes_) return;
  syncTolerances();
  beers_simplex_detail::HolderScope scope(tag);
  routes_->preferStart(scope.tag);
}

size_t BeersSimplex::retainedBytes() const {
  return routes_ ? routes_->retainedBytes() : 0;
}

BeersStatus BeersSimplex::putRetainedIterate(const uint32_t hints) {
  if (!routes_) return BeersStatus::kWarning;
  syncTolerances();
  return routes_->saveIterateForHints(hints) == LpReturn::kOk
             ? BeersStatus::kOk
             : BeersStatus::kWarning;
}

bool BeersSimplex::retainedIterateSaved() const {
  return routes_ && routes_->hintedIterateSaved();
}

void BeersSimplex::deferDualExport() {
  if (routes_) routes_->deferDualExport();
}

void BeersSimplex::shareFrom(BeersSimplexSolver& source) {
  BeersSimplex* other = dynamic_cast<BeersSimplex*>(&source);
  if (!other || !other->routes_ || !routes_) return;
  other->routes_->copySwitchesTo(*routes_);
}

void BeersSimplex::dropRetainedStates() {
  if (!routes_ || keep_retained_) return;
  syncTolerances();
  // The live state hands its basis to the store, then the object's parts
  // are its own again
  keepRoutedAnswer();
  routes_->dropEngineState();
  syncObject();
}

bool BeersSimplex::hasIterateToPut() const {
  return (routes_ && routes_->hasLive()) || hasInvert();
}

bool BeersSimplex::basisInverseRowDense(const BeersLp& /*lp*/,
                                        const BeersInt row,
                                        double* row_vector,
                                        BeersStatus& status) {
  if (!routes_ || !routes_->hasLive()) return false;
  LpReturn lp_status = LpReturn::kOk;
  routes_->basisInverseRowDense(LpIndex(row), row_vector, lp_status);
  status = lp_status == LpReturn::kOk ? BeersStatus::kOk : BeersStatus::kError;
  return true;
}

bool BeersSimplex::reducedRow(const BeersLp& lp, const BeersInt row,
                              const double* basis_inverse_row,
                              double* row_vector, BeersInt* num_nz,
                              BeersInt* indices, BeersStatus& status) {
  if (!routes_ || !routes_->hasLive()) return false;
  LpReturn lp_status = LpReturn::kOk;
  routes_->tableauRowDense(LpIndex(row), row_vector, basis_inverse_row,
                           lp_status);
  status = lp_status == LpReturn::kOk ? BeersStatus::kOk : BeersStatus::kError;
  if (lp_status != LpReturn::kOk) {
    if (num_nz) *num_nz = 0;
    return true;
  }
  if (num_nz) {
    *num_nz = 0;
    for (BeersInt j = 0; j < lp.num_col_; ++j)
      if (row_vector[j] != 0) {
        if (indices) indices[*num_nz] = j;
        ++*num_nz;
      }
  }
  return true;
}

bool BeersSimplex::reducedColumn(const BeersLp& lp, const BeersInt col,
                                 double* col_vector, BeersInt* num_nz,
                                 BeersInt* indices, BeersStatus& status) {
  if (!routes_ || !routes_->hasLive()) return false;
  LpReturn lp_status = LpReturn::kOk;
  routes_->tableauColumnDense(LpIndex(col), col_vector, lp_status);
  status = lp_status == LpReturn::kOk ? BeersStatus::kOk : BeersStatus::kError;
  if (num_nz) {
    *num_nz = 0;
    if (lp_status == LpReturn::kOk)
      for (BeersInt i = 0; i < lp.num_row_; ++i)
        if (col_vector[i] != 0) {
          if (indices) indices[*num_nz] = i;
          ++*num_nz;
        }
  }
  return true;
}

// The factory the object builds its simplex solver with under
// bilevel_simplex_solver = beers-lp (registered by BeersObjectLp.cpp).
BeersSimplexSolver* createBeersSimplex() { return new BeersSimplex(); }
