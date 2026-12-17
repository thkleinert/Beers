/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/BeersLpColdRoute.cpp
 * @brief The node route's cold route (BeersLpColdRoute.h): the shape of a
 * first solve without a basis, the reduced LP behind the host's LP
 * presolve, the clean-up or direct solve of the original LP and the decline.
 */
#include "beers/lp_iface/BeersLpColdRoute.h"

#include <algorithm>
#include <chrono>
#include <memory>
#include <vector>

#include "beers/lp_iface/LpEnginePresets.h"
#include "beers/lp_iface/LpRouteTally.h"

// One cold solve: the request, its tally class and limits, and what the
// stages leave for the next.
struct BeersLpColdRoute::Call {
  Call(const LpSolveRequest& request_in, double work_stop_in,
       std::chrono::steady_clock::time_point whole_start_in,
       LpSolveResult& result_in)
      : request(request_in),
        work_stop(work_stop_in),
        whole_start(whole_start_in),
        result(result_in) {}
  const LpSolveRequest& request;
  // The first solve of a heuristic's auxiliary LP counts under its owner.
  bool aux = false;
  LpRouteClass cls = LpRouteClass::kCold;
  bool work_limited = false;
  double work_stop;
  std::chrono::steady_clock::time_point whole_start;
  LpSolveResult& result;
  // Engine pivots of the stages that did not answer.
  LpCount pivots = 0;
  // Every stage that gave up, by engine reason; the last one is the reason
  // of a decline.
  LpColdStage failed_stage = LpColdStage::kDirect;
  beers::lp::Decline failed_reason = beers::lp::Decline::kNone;
};

// The solve of the original LP on the node route's workspace.
struct BeersLpColdRoute::Original {
  LpSolveRequest request;
  Route::SolveMode mode;
  LpCount limit = 0;
  LpColdStage stage = LpColdStage::kDirect;
  // (test hook: an answered solve of a failing stage is discarded as a
  // rejected-pivot decline)
  bool test_fail = false;
  LpCount attempted = 0;
  int64_t unreliable_before[beers::lp::kDeclineCount];
};

BeersLpRouteHost& BeersLpColdRoute::host() const { return route_.host(); }

double BeersLpColdRoute::secondsSince(
    std::chrono::steady_clock::time_point t) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t)
      .count();
}

double BeersLpColdRoute::workRemaining(const Call& call) const {
  return call.work_limited ? call.work_stop - host().effort() : kLpInf;
}

double BeersLpColdRoute::timeLeft(const Call& call) const {
  return call.request.time_limit < kLpInf
             ? std::max(0.0, call.request.time_limit -
                                 secondsSince(call.whole_start))
             : kLpInf;
}

bool BeersLpColdRoute::answerWithoutBasis(Call& call, LpStatus status) {
  LpSolveResult& result = call.result;
  result = LpSolveResult();
  result.status = status;
  result.call_status = LpReturn::kOk;
  // A work stop carries the host's code of an interrupt, as every
  // work-limit answer does.
  result.native_status = host().nativeStatusCode(
      status == LpStatus::kWorkLimit ? LpStatus::kInterrupted : status);
  result.objective =
      host().objectiveSense() == LpSense::kMaximize ? kLpInf : -kLpInf;
  if (status == LpStatus::kInfeasible) result.objective = -result.objective;
  result.simplex_iterations = call.pivots;
  result.ipm_iterations = 0;
  result.crossover_iterations = 0;
  result.route = LpSolveRoute::kSpecialised;
  result.seconds = secondsSince(call.whole_start);
  route_.last_result = result;
  route_.cold_current = true;
  ++stats_.accepted;
  ++stats_.no_basis;
  lpRouteTallyEvent(call.cls, LpRouteEvent::kAnswered);
  lpRouteTallyIterations(call.cls, call.pivots, 0, 0);
  lpRouteTallySeconds(call.cls, result.seconds, 0);
  return true;
}

void BeersLpColdRoute::noteFailure(Call& call, LpColdStage stage,
                                   beers::lp::Decline reason) {
  ++stats_.unreliable[int(stage)][int(reason)];
  call.failed_stage = stage;
  call.failed_reason = reason;
}

bool BeersLpColdRoute::solve(const LpSolveRequest& request,
                             LpCount iteration_limit, double work_stop,
                             std::chrono::steady_clock::time_point whole_start,
                             LpSolveResult& result, Route::Attempt& attempt) {
  Route& r = route_;
  Call call(request, work_stop, whole_start, result);
  call.aux = (request.hints & kLpHintAuxiliary) != 0;
  call.cls = call.aux ? r.aux_class : LpRouteClass::kCold;
  const LpRouteClass cls = call.cls;
  attempt.cold = true;
  attempt.aux = call.aux;
  attempt.aux_class = r.aux_class;
  ++stats_.solves;
  lpRouteTallyEvent(cls, LpRouteEvent::kOffered);
  const LpMethod method = host().resolvedMethod(request.method);
  const LpSolveDefaults defaults = host().solveDefaults();
  // ---- Shape ----
  // No basis anywhere (a request with one is a warm solve, whatever its
  // start field says), a simplex method, limits left, nothing that needs
  // the host's own solve.
  bool refused = true;
  LpRouteRefusal rule = LpRouteRefusal::kObjectSolve;
  if (host().nativeSolveRequired() ||
      defaults.primal_feasibility_tolerance < 0 ||
      defaults.dual_feasibility_tolerance < 0)
    rule = LpRouteRefusal::kObjectSolve;
  else if (method != LpMethod::kDualSimplex &&
           method != LpMethod::kPrimalSimplex)
    rule = LpRouteRefusal::kMethod;
  else if (r.b.basisValid())
    rule = LpRouteRefusal::kStart;
  else if (iteration_limit <= 0)
    rule = LpRouteRefusal::kIterationLimit;
  else if (request.interrupt &&
           request.interrupt->load(std::memory_order_relaxed))
    rule = LpRouteRefusal::kInterrupt;
  else if (request.time_limit == kLpInf && defaults.time_limit < kLpInf)
    rule = LpRouteRefusal::kTimeLimit;
  else
    refused = false;
  if (refused) {
    lpRouteTallyEvent(cls, LpRouteEvent::kUnshaped);
    lpRouteTallyRefused(cls, rule);
    return false;
  }
  call.work_limited =
      request.work_limit < kLpInf || request.work_deadline < kLpInf;
  if (call.work_limited && !call.aux) {
    lpRouteTallyEvent(cls, LpRouteEvent::kClamped);
    return false;
  }
  attempt.shape = true;
  ++stats_.shaped;
  ++r.stats.attempts;
  // The workspace settings of the LP's later solves: a model outside the
  // pair-tree route runs without the zero-cost entry perturbation.
  // (A heuristic's auxiliary LP is such a model: see Route::trySolve.)
  const bool pair = (request.hints & kLpHintBilevelPairTree) != 0;
  if (!pair && !r.mip_lp) {
    r.mip_lp = true;
    if (r.ws) r.drop();
  }

  // A work-limited request that arrives with nothing left, and a request
  // whose time is used up (the host's answer to both).
  if (call.work_limited && workRemaining(call) <= 0)
    return answerWithoutBasis(call, LpStatus::kWorkLimit);
  if (request.time_limit <= 0)
    return answerWithoutBasis(call, LpStatus::kTimeLimit);

  // ---- Reduction, reduced LP, postsolved basis ----
  const bool presolve =
      request.presolve == LpToggle::kOn ||
      (request.presolve == LpToggle::kDefault &&
       defaults.presolve == LpToggle::kOn);
  bool basis_installed = false;
  if (presolve && host().reducesModels() &&
      reducedStart(call, iteration_limit, defaults, basis_installed))
    return true;

  // ---- The original LP on the workspace ----
  // From the postsolved basis (the clean-up: primal phase 2 when that
  // basis is primal feasible, as a carried basis) or from the slack basis.
  // A pure-pair model's root continues with the root route's requests.
  if (iteration_limit < kLpCountInf && call.pivots >= iteration_limit)
    return answerWithoutBasis(call, LpStatus::kIterationLimit);
  if (call.work_limited && workRemaining(call) <= 0)
    return answerWithoutBasis(call, LpStatus::kWorkLimit);
  Original original;
  original.request = request;
  original.request.start = LpStart::kWarm;
  original.request.presolve = LpToggle::kOff;
  original.request.hints = request.hints & ~uint32_t(kLpHintColdStart);
  if (pair) original.request.hints |= kLpHintBilevelRoot;
  original.limit = iteration_limit < kLpCountInf
                       ? iteration_limit - call.pivots
                       : kLpCountInf;
  original.stage =
      basis_installed ? LpColdStage::kCleanup : LpColdStage::kDirect;
  const auto original_start = std::chrono::steady_clock::now();
  std::copy(r.stats.unreliable, r.stats.unreliable + beers::lp::kDeclineCount,
            original.unreliable_before);
  const int64_t loads_before = r.stats.loads;
  // From the slack basis the dual simplex first, whatever the method (see
  // the reduced LP, reducedStart); the primal simplex answers what it
  // gives up on (primalRetryFromSlack).
  original.mode.cold_solve = true;
  original.mode.aux_solve = call.aux;
  // The postsolved basis the host holds is the solve's carried start;
  // without it, no basis is carried.  A solve clears carried as it starts;
  // one that declines before (its workspace refused) leaves the clear to
  // afterDecline, which the facade calls after every decline.
  r.carried = basis_installed;
  original.test_fail = (test_fail_ & (1 << int(original.stage))) != 0;
  original.mode.work_left = workRemaining(call);
  bool ok = r.solve(original.request, original.mode, original.limit,
                    whole_start, result, original.attempted);
  if (ok && original.test_fail) ok = discard(call, original);
  if (!ok) {
    noteOriginalFailure(call, original);
    call.pivots += original.attempted;
    ok = primalRetryFromSlack(call, original, basis_installed);
  }
  // The workspace of a pure-pair root is the root route's: its load counts
  // with that route's loads.
  if (pair) r.stats.root_loads += r.stats.loads - loads_before;
  stats_.original_seconds += secondsSince(original_start);
  const double engine_seconds = secondsSince(whole_start);
  if (ok) {
    const LpCount own = std::max<LpCount>(0, result.simplex_iterations);
    if (basis_installed)
      stats_.cleanup_iterations += own;
    else
      stats_.direct_iterations += own;
    result.simplex_iterations = own + call.pivots;
    result.route = LpSolveRoute::kSpecialised;
    result.seconds = engine_seconds;
    r.last_result = result;
    if (pair) r.root_state = true;
    ++stats_.accepted;
    lpRouteTallyEvent(cls, LpRouteEvent::kAnswered);
    lpRouteTallyIterations(cls, result.simplex_iterations, 0, 0);
    lpRouteTallySeconds(cls, engine_seconds, 0);
    return true;
  }
  // Declined.  The host keeps the postsolved basis (the clean-up declined)
  // or none; the engine's unfinished basis is not handed over.
  r.retired = std::move(r.live);
  r.current = false;
  ++stats_.declined;
  ++r.stats.declined;
  attempt.declined = true;
  attempt.attempted = call.pivots;
  if (call.aux)
    lpRouteTallyHeuristicDecline(cls, int(call.failed_reason));
  else
    lpRouteTallyColdDecline(call.failed_stage, int(call.failed_reason));
  lpRouteTallyEvent(cls, LpRouteEvent::kDeclined);
  lpRouteTallyIterations(cls, 0, call.pivots, 0);
  lpRouteTallySeconds(cls, engine_seconds, 0);
  return false;
}

bool BeersLpColdRoute::reducedStart(Call& call, LpCount iteration_limit,
                                    const LpSolveDefaults& defaults,
                                    bool& basis_installed) {
  Route& r = route_;
  const LpSolveRequest& request = call.request;
  ++stats_.reductions;
  const auto reduce_start = std::chrono::steady_clock::now();
  LpReduction reduction;
  const LpReturn reduced_status = host().reduceModel(timeLeft(call), reduction);
  stats_.reduce_seconds += secondsSince(reduce_start);
  if (reduction.work > 0) {
    if (!reduction.booked) host().chargeEngine(reduction.work);
    r.stats.ticks += reduction.work;
  }
  if (reduced_status == LpReturn::kOk &&
      reduction.decided == LpStatus::kTimeLimit) {
    host().releaseReduction();
    return answerWithoutBasis(call, LpStatus::kTimeLimit);
  }
  const LpModel& model = reduction.model;
  const bool empty = model.num_col == 0 && model.num_row == 0;
  const bool solvable = model.num_col > 0 && model.num_row > 0;
  bool optimal = false;
  LpBasis reduced_basis;
  std::vector<double> x, d, y;
  if (reduced_status != LpReturn::kOk ||
      reduction.decided != LpStatus::kNotSolved || !reduction.changed ||
      !(empty || solvable)) {
    // Nothing removed, the LP decided by the reduction (the certificate
    // comes from the solve of the original LP), or a reduced LP with
    // columns and no rows (or the reverse).
    ++stats_.reduction_skips;
  } else if (empty) {
    reduced_basis.valid = true;
    reduced_basis.exact = true;
    optimal = true;
  } else {
    // An engine of its own for the reduced LP, in the configuration of
    // an engine that answers alone (certified infeasibility, the
    // standalone recoveries of the dual loop, entry perturbation on every
    // solve) but without the engine's own restarts before a decline
    // (Config::recoverDeclines stays off): a reduced LP it gives up on
    // is rare, and the solve of the original LP takes it.
    const auto solve_start = std::chrono::steady_clock::now();
    std::unique_ptr<beers::lp::DualSimplex> ds(new beers::lp::DualSimplex);
    lp_iface_engine_presets::applyStandalonePreset(
        *ds, defaults.primal_feasibility_tolerance,
        defaults.dual_feasibility_tolerance, uint32_t(defaults.random_seed),
        false);
    if (!ds->load(model)) {
      noteFailure(call, LpColdStage::kReduced, beers::lp::Decline::kNoModel);
    } else {
      beers::lp::Request engine_request;
      engine_request.iterationLimit = iteration_limit;
      engine_request.timeLimit = timeLeft(call);
      engine_request.interrupt = request.interrupt;
      // The rate chargeWork books the solve's work at.
      if (call.work_limited)
        engine_request.workLimit =
            std::max(0.0, workRemaining(call)) / kBeersLpTickScale;
      // The reduced LP is solved from the slack basis by the engine's
      // dual simplex whatever the requested method: a request asks for
      // the primal simplex for a start it holds primal feasible (the
      // alternation of PADM, which only changes costs) or because the
      // standard dual simplex has no descent measure on a cold zero-cost
      // root, and neither holds here: the slack basis is no primal
      // feasible start, and the standalone engine perturbs every
      // structural at entry.  The answer is the same LP optimum.  From
      // the slack basis the engine's primal simplex (phase 1, then phase
      // 2) took a multiple of the dual's iterations on every measured
      // LP: neos-873061's zero-cost reduced root (4846 rows) 75.7k
      // against 10.4k, mushroom-best's PADM 1st block (8577 reduced
      // rows) 10734 against 5617 and 12819 against 218 (2026-11-24).
      beers::lp::Edits bounds;
      bounds.full = true;
      bounds.colLower = model.col_lower.data();
      bounds.colUpper = model.col_upper.data();
      bounds.rowLower = model.row_lower.data();
      bounds.rowUpper = model.row_upper.data();
      const beers::lp::Result res = ds->solveFromBasis(
          LpBasis(), engine_request, beers::lp::WeightMode::kExactIfSmall,
          &bounds);
      r.chargeWork(ds->factor().iterationWork());
      r.step_max = std::max(r.step_max, ds->maxStepWork());
      call.pivots += res.iterations;
      stats_.reduced_iterations += res.iterations;
      stats_.reduced_seconds += secondsSince(solve_start);
      if (res.recovery != beers::lp::Recovery::kNone)
        lpRouteTallyRecovered(int(res.recovery));
      lpRouteTallySmallPivotRestart(res.smallPivotRestart);
      beers::lp::Status status = res.status;
      beers::lp::Decline reason = res.reason;
      if (test_fail_ & (1 << int(LpColdStage::kReduced))) {
        status = beers::lp::Status::kUnreliable;
        reason = beers::lp::Decline::kPivotRejected;
      }
      switch (status) {
        case beers::lp::Status::kOptimal:
          ds->getColValues(x);
          ds->getColDuals(d);
          ds->getRowDuals(y);
          ds->getBasis(reduced_basis);
          optimal = reduced_basis.valid;
          break;
        case beers::lp::Status::kTimeLimit:
          host().releaseReduction();
          return answerWithoutBasis(call, LpStatus::kTimeLimit);
        case beers::lp::Status::kInterrupted:
          host().releaseReduction();
          return answerWithoutBasis(call, LpStatus::kInterrupted);
        case beers::lp::Status::kIterationLimit:
          if (res.workStop) {
            host().releaseReduction();
            return answerWithoutBasis(call, LpStatus::kWorkLimit);
          }
          if (!res.internalCap) {
            host().releaseReduction();
            return answerWithoutBasis(call, LpStatus::kIterationLimit);
          }
          noteFailure(call, LpColdStage::kReduced, beers::lp::Decline::kStall);
          break;
        case beers::lp::Status::kUnreliable:
          noteFailure(call, LpColdStage::kReduced, reason);
          break;
        case beers::lp::Status::kInfeasible:
          // Proven by the standalone engine's certified rule, and a
          // reduction keeps infeasibility: answered without a basis, as
          // the host's presolved solve answers an infeasible reduced LP
          // (no basis, no ray; the caller's dual proof needs a basis).
          // Solving the original LP from the slack basis for its Farkas
          // ray cost supportcase19_50_50's root (2.1M columns) 230k
          // pivots and the time limit after the reduced LP was proven
          // infeasible in 15k.
          ++stats_.reduced_infeasible;
          host().releaseReduction();
          return answerWithoutBasis(call, LpStatus::kInfeasible);
        default:
          // Unbounded: the original LP's solve gives the status with its
          // certificate.
          break;
      }
    }
  }
  if (optimal) {
    ++stats_.reduced_optimal;
    const auto expand_start = std::chrono::steady_clock::now();
    LpBasis basis;
    std::vector<double> col_value;
    basis_installed =
        host().expandReduced(reduced_basis, x, d, y, basis, col_value) ==
            LpReturn::kOk &&
        basis.col_status.size() == size_t(r.b.modelCols()) &&
        basis.row_status.size() == size_t(r.b.modelRows()) &&
        host().setBasis(r.b.engineBasisForHost(basis)) != LpReturn::kError &&
        host().basisValid();
    stats_.expand_seconds += secondsSince(expand_start);
    if (!basis_installed)
      noteFailure(call, LpColdStage::kReduced, beers::lp::Decline::kNoFactor);
  }
  host().releaseReduction();
  return false;
}

void BeersLpColdRoute::noteOriginalFailure(Call& call, Original& original) {
  const int64_t* unreliable = route_.stats.unreliable;
  bool any = false;
  for (int k = 0; k < beers::lp::kDeclineCount; ++k)
    for (int64_t n = unreliable[k] - original.unreliable_before[k]; n > 0;
         --n) {
      noteFailure(call, original.stage, beers::lp::Decline(k));
      any = true;
    }
  if (!any) noteFailure(call, original.stage, beers::lp::Decline::kNoModel);
  std::copy(unreliable, unreliable + beers::lp::kDeclineCount,
            original.unreliable_before);
}

bool BeersLpColdRoute::discard(Call& call, Original& original) {
  route_.live.reset();
  route_.current = false;
  ++route_.stats.unreliable[int(beers::lp::Decline::kPivotRejected)];
  original.attempted = std::max<LpCount>(0, call.result.simplex_iterations);
  return false;
}

bool BeersLpColdRoute::primalRetryFromSlack(Call& call, Original& original,
                                            bool basis_installed) {
  if (basis_installed || original.mode.cold_primal ||
      !(original.limit == kLpCountInf || original.attempted < original.limit))
    return false;
  // The dual simplex gave up from the slack basis: the primal simplex
  // from the slack basis answers what a dual path cannot (an unbounded LP
  // ends with a verified ray).
  route_.live.reset();
  route_.current = false;
  original.mode.cold_primal = true;
  const LpCount primal_limit = original.limit < kLpCountInf
                                   ? original.limit - original.attempted
                                   : kLpCountInf;
  original.attempted = 0;
  original.mode.work_left = workRemaining(call);
  bool ok = route_.solve(original.request, original.mode, primal_limit,
                         call.whole_start, call.result, original.attempted);
  if (ok && original.test_fail) ok = discard(call, original);
  if (!ok) {
    noteOriginalFailure(call, original);
    call.pivots += original.attempted;
  }
  return ok;
}
