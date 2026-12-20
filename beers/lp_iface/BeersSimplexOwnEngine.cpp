// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The own-engine part of the engine implementation of the simplex solver
// (see BeersSimplexOwnEngine.h)
#include "beers/lp_iface/BeersSimplexOwnEngine.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

#include "beers/lp_data/Highs.h"
#include "beers/lp/DualSimplex.h"
#include "beers/lp_iface/BeersHighsConversions.h"
#include "beers/lp_iface/LpEngineConventions.h"
#include "beers/lp_iface/LpEnginePresets.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "lp_data/HighsLpSolverObject.h"
#include "lp_data/HighsModelUtils.h"
#include "lp_data/HighsSolution.h"
#include "util/HighsUtils.h"


// What one engine solve gave: the result of the attempt that ended it,
// the iterations of every attempt, and whether the answer is one the
// object may report (Optimal, Infeasible with a ray, Unbounded with a
// ray, Cutoff, the caller's limits, an interrupt).
struct BeersSimplexOwnEngine::Outcome {
  beers::lp::Result res;
  LpCount iterations = 0;
  bool answered = false;
  bool has_state = false;
  HighsModelStatus model_status = HighsModelStatus::kUnknown;
};

struct BeersSimplexOwnEngine::PollContext {
  BeersSimplexOwnEngine* self = nullptr;
  HighsCallback* callback = nullptr;
  HighsInt iteration_base = 0;
};

namespace {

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

// The own engine's rules (the node route and the cleanup lane have their
// own; TestBeersLpRouteHost pins all three): Infeasible only with a ray, an
// iteration limit only when it is not the engine's internal cap; the
// answer's model status is modelStatusOfEngine's.
bool BeersSimplexOwnEngine::answered(const beers::lp::Result& res) {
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

BeersSimplexOwnEngine::BeersSimplexOwnEngine(BeersSimplexCounts& counts,
                                             HighsRayRecord& dual_ray,
                                             HighsRayRecord& primal_ray)
    : counts_(counts), dual_ray_(dual_ray), primal_ray_(primal_ray) {
  stats_.initialise();
  stats_.valid = false;
}

BeersSimplexOwnEngine::~BeersSimplexOwnEngine() = default;

void BeersSimplexOwnEngine::clearRayRecords() {
  dual_ray_.clear();
  primal_ray_.clear();
}

bool BeersSimplexOwnEngine::prepare(const HighsLp& lp, const BeersOptions& options,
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
  // An engine that answers alone, with the engine's own restarts before a
  // decline.
  lp_iface_engine_presets::applyStandalonePreset(*ds, options.primal_feasibility_tolerance,
                                                 options.dual_feasibility_tolerance,
                                                 uint32_t(options.random_seed), true);
  LpModel model;
  lp_iface_conversions::lpModelOf(lp, model);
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

void BeersSimplexOwnEngine::chargeWork() {
  if (!ds_) return;
  // The node route's calibration: one engine tick costs about the wall of
  // one HiGHS simplex tick.
  ticks_ += meter_.charge(ds_->factor().iterationWork()) * kBeersLpTickScale;
  noteSolveStats();
}

bool BeersSimplexOwnEngine::pollCallback(void* data, LpCount iterations) {
  PollContext& c = *static_cast<PollContext*>(data);
  c.self->chargeWork();
  HighsCallback& cb = *c.callback;
  if (!cb.user_callback || !cb.active[kCallbackSimplexInterrupt]) return false;
  cb.clearHighsCallbackOutput();
  cb.data_out.simplex_iteration_count =
      c.iteration_base + HighsInt(iterations);
  return cb.callbackAction(kCallbackSimplexInterrupt, "Simplex interrupt");
}

void BeersSimplexOwnEngine::runEngine(const HighsLp& lp, const HighsBasis* start,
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
  if (start) lp_iface_conversions::basisFromCaller(*start, basis);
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
      editsFromLog(dirty_, true, lp.col_cost_.data(), edits);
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
  if (!answered(outcome.res) &&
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
  outcome.answered = answered(outcome.res);
  outcome.has_state = ds.hasState();
  outcome.model_status =
      outcome.answered
          ? lp_iface_conversions::modelStatusOfEngine(outcome.res.status)
          : HighsModelStatus::kUnknown;
  counts_.iterations += outcome.iterations;
  state_ok_ = outcome.has_state;
  basis_replaced_ = false;
}

void BeersSimplexOwnEngine::engineBasis(HighsBasis& basis) const {
  const beers::lp::DualState& s = ds_->state();
  const int n = ds_->numCol(), m = ds_->numRow();
  basis.col_status.resize(size_t(n));
  basis.row_status.resize(size_t(m));
  for (int v = 0; v < n + m; ++v) {
    // The HiGHS simplex's convention for a fixed variable: by the sign of its
    // dual (a row's dual is reported with the opposite sign)
    const uint8_t engine_status = s.status[size_t(v)];
    const LpBasisStatus own =
        engine_status != beers::lp::kVarFixed
            ? lp_engine_conventions::statusNotFixed(engine_status)
        : v < n ? lp_engine_conventions::statusFixedCol(ds_->colDual(v))
                : lp_engine_conventions::statusFixedRow(ds_->rowDual(v - n));
    const HighsBasisStatus status = lp_iface_conversions::highsBasisStatus(own);
    if (v < n)
      basis.col_status[size_t(v)] = status;
    else
      basis.row_status[size_t(v - n)] = status;
  }
}

bool BeersSimplexOwnEngine::basisIsEngineState(const HighsBasis& basis) const {
  if (!ds_ || !ds_->hasState()) return false;
  const int n = ds_->numCol(), m = ds_->numRow();
  if (basis.col_status.size() != size_t(n) ||
      basis.row_status.size() != size_t(m))
    return false;
  HighsBasis engine;
  engineBasis(engine);
  return engine.col_status == basis.col_status &&
         engine.row_status == basis.row_status;
}

void BeersSimplexOwnEngine::exportAnswer(const HighsLp& lp, const Outcome& outcome,
                                         HighsSolution& solution, HighsBasis& basis) {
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
  // them, as the HiGHS simplex keeps its own (the object saves and restores the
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

HighsStatus BeersSimplexOwnEngine::solve(HighsLpSolverObject& solver_object,
                                         const BeersSimplexSolveKind kind) {
  HighsLp& lp = solver_object.lp_;
  const BeersOptions& options = solver_object.options_;
  HighsBasis& basis = solver_object.basis_;
  HighsSolution& solution = solver_object.solution_;
  HighsInfo& info = solver_object.highs_info_;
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
    // The skeleton's limits, as the HiGHS simplex reads them: the iteration
    // count is cumulative over the run, the time limit on its run clock,
    // the objective bound a dual cutoff when minimising.
    if (options.simplex_iteration_limit < kHighsIInf)
      request.iterationLimit = std::max<LpCount>(
          0, LpCount(options.simplex_iteration_limit) -
                 LpCount(info.simplex_iteration_count));
    if (options.time_limit < kHighsInf)
      request.timeLimit =
          std::max(0.0, options.time_limit - solver_object.timer_.read());
    if (options.objective_bound < kHighsInf &&
        lp.sense_ == ObjSense::kMinimize)
      request.cutoff = options.objective_bound;
    PollContext poll;
    poll.self = this;
    poll.callback = &solver_object.callback_;
    poll.iteration_base = info.simplex_iteration_count;
    if (solver_object.callback_.user_callback &&
        solver_object.callback_.active[kCallbackSimplexInterrupt]) {
      request.poll = &BeersSimplexOwnEngine::pollCallback;
      request.pollData = &poll;
    }
    runEngine(lp, has_start && !warm ? &basis : nullptr, warm, false,
              methodFor(kind, options, has_start || warm), request, outcome);
  }
  exportAnswer(lp, outcome, solution, basis);
  info.simplex_iteration_count += HighsInt(outcome.iterations);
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
  // The objective of the point the solve ended at, as the HiGHS simplex
  // reports it for every status
  info.objective_function_value =
      point ? lp.objectiveValue(solution.col_value) : 0;
  if (solution.value_valid)
    getLpKktFailures(options, lp, solution, basis, info);
  else {
    info.primal_solution_status = kSolutionStatusNone;
    info.dual_solution_status = kSolutionStatusNone;
  }
  if (outcome.model_status == HighsModelStatus::kOptimal) {
    info.num_complementarity_violations = 0;
    info.max_complementarity_violation = 0;
  }
  if (!outcome.answered) ++counts_.unanswered;
  lpRouteTallySeamSimplex(outcome.iterations, outcome.answered);
  return highsStatusFromHighsModelStatus(outcome.model_status);
}

HighsStatus BeersSimplexOwnEngine::directResolve(BeersSimplexResolveState& state,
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
  const HighsLp& lp = state.lp;
  const BeersOptions& options = state.options;
  state.info.invalidate();
  Outcome outcome;
  // The object's basis statuses as they are now: the held ones while the
  // basis is pending.
  HighsBasis current = state.basis;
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
    if (request.time_limit < kHighsInf) req.timeLimit = request.time_limit;
    if (request.objective_cutoff < kHighsInf &&
        lp.sense_ == ObjSense::kMinimize)
      req.cutoff = request.objective_cutoff;
    PollContext poll;
    poll.self = this;
    poll.callback = &state.callback;
    poll.iteration_base = 0;
    if (state.callback.user_callback &&
        state.callback.active[kCallbackSimplexInterrupt]) {
      req.poll = &BeersSimplexOwnEngine::pollCallback;
      req.pollData = &poll;
    }
    // The basis is valid and useful by the predicate.
    runEngine(lp, warm ? nullptr : &current, warm, true,
              methodFor(BeersSimplexSolveKind::kIncumbent, options, true), req,
              outcome);
  }
  // The answer into the held parts, then what the skeleton's KKT check
  // writes, on the same vectors.
  HighsSolution answer;
  HighsBasis answer_basis = current;
  exportAnswer(lp, outcome, answer, answer_basis);
  answer.value_valid = outcome.has_state && outcome.answered;
  answer.dual_valid = answer.value_valid;
  answer_basis.valid = true;
  answer_basis.alien = false;
  answer_basis.useful = true;
  answer_basis.was_alien = false;
  answer_basis.debug_origin_name = "Beers LP simplex";
  state.model_status = outcome.model_status;
  state.info.simplex_iteration_count = HighsInt(outcome.iterations);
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
  return highsStatusFromHighsModelStatus(state.model_status);
}

void BeersSimplexOwnEngine::exportHeld(const uint8_t parts,
                                       HighsSolution& solution,
                                       HighsBasis& basis) const {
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

void BeersSimplexOwnEngine::clear() {
  ds_.reset();
  loaded_lp_ = nullptr;
  foreign_ = false;
  stale_ = true;
  state_ok_ = false;
  basis_replaced_ = false;
  log_complete_ = false;
  dirty_.clear();
  held_solution_ = HighsSolution();
  held_basis_ = HighsBasis();
  saved_.reset();
  has_saved_ = false;
  basic_index_.clear();
  clearRayRecords();
  // The statistics record goes with the solver data, as the HiGHS simplex's
  stats_.initialise();
}

void BeersSimplexOwnEngine::invalidate() {
  state_ok_ = false;
  log_complete_ = false;
  dirty_.clear();
  stats_.initialise();
}

void BeersSimplexOwnEngine::noteEdits(const int kind, const HighsLp& lp,
                                      const HighsIndexCollection& changed) {
  // Ray records stay until the next solve, as the HiGHS simplex keeps its own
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
    for (HighsInt k = 0; k < HighsInt(changed.mask_.size()); ++k)
      if (changed.mask_[size_t(k)]) set.push_back(LpIndex(k));
    dirty_.note(kind, LpIndex(set.size()), set.data(), dim, total);
  } else {
    dirty_.noteRange(kind, 0, dim - 1, dim, total);
  }
}

void BeersSimplexOwnEngine::structuralEdit() {
  // The engine reloads the LP at the next solve and starts from the
  // object's basis, which the object keeps in step with the edit.
  stale_ = true;
  state_ok_ = false;
  has_saved_ = false;
  dirty_.clear();
  clearRayRecords();
}

void BeersSimplexOwnEngine::appendRows(const HighsLp& lp,
                                       const HighsSparseMatrix& new_rows) {
  const HighsInt k = new_rows.num_row_;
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

void BeersSimplexOwnEngine::lpRewritten() {
  // A reload, keeping the ray records: the object's rewrites around a
  // solve (restoring infinite costs, unscaling) leave its answer standing
  stale_ = true;
  state_ok_ = false;
  has_saved_ = false;
  dirty_.clear();
}

HighsStatus BeersSimplexOwnEngine::installBasis(const HighsLp& lp,
                                                const BeersOptions& options,
                                                HighsBasis& basis) {
  if (!prepare(lp, options, false)) return HighsStatus::kError;
  const bool repair = basis.alien || !basis.valid;
  // The statuses as given: an alien basis (any statuses of the LP's
  // dimensions, for example without a single basic variable) is a start
  // the engine's factor completes
  if (basis.col_status.size() != size_t(lp.num_col_) ||
      basis.row_status.size() != size_t(lp.num_row_))
    return HighsStatus::kError;
  LpBasis start;
  lp_iface_conversions::basisFromCaller(basis, start);
  start.valid = true;
  // The engine's factor completes a short basis by logicals and replaces
  // the columns of a singular one; an exact basis must factor as it is.
  if (!ds_->installBasis(start, beers::lp::WeightMode::kExactIfSmall)) {
    state_ok_ = false;
    return HighsStatus::kError;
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
    return HighsStatus::kError;
  }
  return HighsStatus::kOk;
}

bool BeersSimplexOwnEngine::ownInvert() const {
  // A factor of the presolved LP (foreign) is never served for the
  // object's incumbent LP
  return ds_ && !stale_ && !foreign_ && state_ok_ && ds_->hasState();
}

const HighsInt* BeersSimplexOwnEngine::basicIndex() const {
  if (!ownInvert()) return nullptr;
  const std::vector<int32_t>& head = ds_->basicHeader();
  basic_index_.assign(head.begin(), head.end());
  return basic_index_.data();
}

bool BeersSimplexOwnEngine::isNonbasic(const HighsInt var) const {
  if (!ownInvert()) return false;
  return ds_->state().status[size_t(var)] != beers::lp::kVarBasic;
}

void BeersSimplexOwnEngine::basisSolve(const HighsLp& lp, HVector& vector,
                                       const bool transpose) {
  const HighsInt m = lp.num_row_;
  std::vector<double> rhs(static_cast<size_t>(m)), out(static_cast<size_t>(m), 0.0);
  for (HighsInt i = 0; i < m; ++i) rhs[size_t(i)] = vector.array[size_t(i)];
  vector.clear();
  if (!ownInvert()) return;
  // The object's basis matrix has the logical column +e_i, the engine's
  // -e_i (LpEngineConventions.h).
  const std::vector<int32_t>& head = ds_->basicHeader();
  const int n = ds_->numCol();
  if (transpose)
    lp_engine_conventions::negateAtLogicals(head.data(), int(m), n,
                                            rhs.data());
  if (!ds_->basisSolve(rhs.data(), out.data(), transpose)) return;
  if (!transpose)
    lp_engine_conventions::negateAtLogicals(head.data(), int(m), n,
                                            out.data());
  for (HighsInt i = 0; i < m; ++i)
    if (out[size_t(i)] != 0) {
      vector.array[size_t(i)] = out[size_t(i)];
      vector.index[size_t(vector.count++)] = i;
    }
}

void BeersSimplexOwnEngine::basisInverseRow(const HighsLp& lp,
                                            const HighsInt row,
                                            const double value,
                                            HVector& row_ep) {
  const HighsInt m = lp.num_row_;
  if (!ownInvert() || row < 0 || row >= m) return;
  std::vector<double> out(size_t(m), 0);
  if (!ds_->basisInverseRow(int(row), out.data())) return;
  const double sign = lp_engine_conventions::logicalAt(
                          ds_->basicHeader().data(), int(row), ds_->numCol())
                          ? -value
                          : value;
  for (HighsInt i = 0; i < m; ++i)
    if (out[size_t(i)] != 0) {
      row_ep.array[size_t(i)] = sign * out[size_t(i)];
      row_ep.index[size_t(row_ep.count++)] = i;
    }
}

double BeersSimplexOwnEngine::basisCondition(const HighsLp& lp,
                                             const bool exact) const {
  if (!ownInvert()) return kHighsInf;
  beers::lp::DualSimplex& ds = *ds_;
  const int m = int(lp.num_row_), n = int(lp.num_col_);
  if (m == 0) return 1;
  const std::vector<int32_t>& head = ds.basicHeader();
  // ||B||_1 of the object's basis matrix (logical columns +e_i)
  const double norm_b = lp_engine_conventions::basisMatrixNorm1(
      head.data(), m, n, lp.a_matrix_.start_.data(),
      lp.a_matrix_.value_.data());
  return lp_engine_conventions::conditionBySolves(
      norm_b, m, exact,
      [&ds](const double* rhs, double* out, const bool transpose) {
        return ds.basisSolve(rhs, out, transpose);
      });
}

void BeersSimplexOwnEngine::putIterate() {
  if (!ownInvert()) return;
  if (!saved_) saved_.reset(new beers::lp::Checkpoint);
  ds_->checkpoint(*saved_);
  ds_->getBasis(saved_basis_);
  saved_generation_ = ds_->generation();
  has_saved_ = true;
}

HighsStatus BeersSimplexOwnEngine::getIterate(HighsLp& lp, HighsBasis& basis) {
  if (!has_saved_) return HighsStatus::kError;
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
    lp_iface_conversions::basisStatusesToObject(saved_basis_, basis);
  }
  basis.valid = true;
  basis.alien = false;
  basis.useful = true;
  basis.was_alien = false;
  basis.debug_origin_name = "Beers LP simplex iterate";
  return HighsStatus::kOk;
}

bool BeersSimplexOwnEngine::factorRowCompatible(const HighsInt num_row) const {
  // The routes' workspace follows the LP's rows itself
  return !ownInvert() || ds_->numRow() == int(num_row);
}

// The statistics record of the last solve, as the HiGHS simplex keeps it of
// each simplex solve: valid, its iterations, its factor builds, the fill
// of the last build (entries of L and U and the pivots) and the entries of
// the basis matrix at the last build. The engine measures no densities of
// its solves; those stay 0 (as initialised). Called at every work charge,
// which is at the end of every engine solve of this implementation (and
// at its polls): the
// first charge of a solve takes as its base the totals of the solve
// before, which no engine work separates from it but basis installs,
// whose builds count to the next solve. The routes' answers are solves of
// the routes' own engines and are not in the record.
void BeersSimplexOwnEngine::noteSolveStats() {
  StatsTotals now;
  // Dual and primal iterations (primal phase 1 counts with the primal)
  now.iterations = int64_t(ds_->counters().iterations) +
                   int64_t(ds_->counters().primalIterations);
  now.builds = int64_t(ds_->factor().refactorBuilds());
  if (stats_engine_ != ds_->serial()) {
    // A new engine (the old one was dropped): its totals start at 0
    stats_engine_ = ds_->serial();
    stats_seen_ = StatsTotals();
    stats_key_ = -1;
  }
  const int64_t key = counts_.solves + counts_.direct;
  if (key != stats_key_) {
    stats_key_ = key;
    stats_base_ = stats_seen_;
  }
  // The basis matrix entries are those of the last build: counted again
  // only when there was one (a poll charges once per iteration)
  const bool built = now.builds != stats_seen_.builds || !stats_.valid;
  stats_seen_ = now;
  stats_.valid = true;
  stats_.iteration_count = HighsInt(now.iterations - stats_base_.iterations);
  stats_.num_invert = HighsInt(now.builds - stats_base_.builds);
  stats_.last_invert_num_el = HighsInt(ds_->factor().lastRefactorFill());
  if (!built) return;
  double entries = 0;
  if (loaded_lp_ && loaded_lp_->a_matrix_.isColwise()) {
    const HighsLp& lp = *loaded_lp_;
    for (const int32_t v : ds_->basicHeader())
      entries += v < int32_t(lp.num_col_)
                     ? double(lp.a_matrix_.start_[size_t(v) + 1] -
                              lp.a_matrix_.start_[size_t(v)])
                     : 1.0;
  }
  stats_.last_factored_basis_num_el = HighsInt(entries);
}

const double* BeersSimplexOwnEngine::dualEdgeWeights() const {
  if (!ownInvert()) return nullptr;
  const beers::lp::DualState& state = ds_->state();
  return state.valid && state.w.size() == ds_->basicHeader().size()
             ? state.w.data()
             : nullptr;
}
