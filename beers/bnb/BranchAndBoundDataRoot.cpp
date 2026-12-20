// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Portions derived from HiGHS 1.15.1 highs/mip/HighsMipSolverData.cpp; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of BranchAndBoundData written for Beers: the SD/EF finalization
// of the presolved root model, the root LP seeded from the first LP's
// basis, and the Beers steps of runSetup (the reset of the pair search
// state, the lambda structures, the infeasibility trace, the bilevel rules
// of the symmetry gate and the model sentence), and the Beers steps of a
// root separation round (the template-only round exit, the tailing-off rule
// of the root cut lane and the separation trace).  The members of HiGHS
// origin are in beers/bnb/BranchAndBoundData.cpp.
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "beers/bnb/LambdaCleanup.h"
#include "beers/bnb/LambdaProbe.h"
#include "beers/bnb/SdRootAggregate.h"
#include "beers/bnb/BranchAndBoundData.h"

using namespace beers::bnb;

// SD/EF finalization phase (see the header comment): the explicit tail of
// runMipPresolve, so the pipeline reads presolve -> SD/EF finalization ->
// root.
void BranchAndBoundData::finalizeRootModel() {
  // Root SD aggregation (bilevel_sd_root_block, default on): derive on the
  // freshly presolved model and append the rows BEFORE runSetup builds any
  // row-indexed structure, so they are ordinary model rows everywhere (node
  // LPs, propagation, conflicts).  Self-gates on the aggregate_root template
  // and fires once per solve (sd_root_agg_rows_done).  The corner rows and
  // the aggregated row reach the solve only here, as permanent model rows;
  // there is no cut-pool delivery of them (SdRootAggregate.h).
  if (mipsolver.modelstatus_ == HighsModelStatus::kNotset)
    addSdRootAggregateModelRows(*this);
}

bool BranchAndBoundData::seedRootLpFromFirstLp() {
  // The SD root block already solved this LP (docs/sd_architecture.md);
  // measured: opm2's first root LP 12.5 s -> 0.09 s (docs/root_lp_racing.md).
  if (!sd_root_.sd_seed_root_lp || !sd_root_.sd_first_lp_basis.valid) return false;
  sd_root_.sd_seed_root_lp = false;  // one shot
  const HighsInt num_col = mipsolver.numCol();
  const HighsInt num_row = mipsolver.numRow();
  if ((HighsInt)sd_root_.sd_first_lp_basis.col_status.size() != num_col ||
      (HighsInt)sd_root_.sd_first_lp_basis.row_status.size() > num_row) {
    sd_root_.sd_first_lp_basis = HighsBasis();
    sd_root_.sd_first_lp_iters = 0;
    sd_root_.sd_first_lp_ticks = 0.0;
    return false;
  }
  const HighsInt first_rows = (HighsInt)sd_root_.sd_first_lp_basis.row_status.size();
  HighsBasis basis = sd_root_.sd_first_lp_basis;
  sd_root_.sd_first_lp_basis = HighsBasis();
  // Rows appended after the first LP (the aggregated strong-duality row)
  // are basic: the basis stays dual feasible and the dual simplex re-solves
  // across them.
  basis.row_status.resize(num_row, HighsBasisStatus::kBasic);
  basis.valid = true;
  basis.alien = true;
  basis.useful = true;
  getLp().setBasis(basis);
  getLp().setRootSeedLaterRows(num_row - first_rows);
  // The first LP did this root's cold solve; count it for the root LP.
  getLp().creditRootWork(sd_root_.sd_first_lp_iters);
  sd_root_.sd_first_lp_iters = 0;
  // ... and its ticks to root_lp_.firstlp_ticks_, the root primal stack's
  // yardstick for the root LP's cost.
  sd_root_.root_seed_ticks_ += sd_root_.sd_first_lp_ticks;
  sd_root_.sd_first_lp_ticks = 0.0;
  if (beers::util::beers_verbose())
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "[sd-root-agg] root LP seeded with the first LP's basis "
                 "(%d later rows basic)\n",
                 (int)(num_row - first_rows));
  return true;
}

// runSetup's reset of the pair search state that each search phase starts
// afresh: the complementarity node-cut regime, the root LP snapshot of
// the reduced-cost pass, and the complementarity probe's per-setup budget
// and LP.
void BranchAndBoundData::resetComplementaritySetupState() {
  // Fresh regime of the complementarity node cuts for this search phase
  // (see CutGlobalizeState): reset on each restart, as a separator is.
  cut_globalize_.reset();
  compl_root_.clear();
  // Re-arm the probe only when the last restart actually changed the model
  // (compl_probe_.rearm, set by performRestart; true on the first setup).
  // An unchanged rebuild leaves cutoff and domain as the previous pass saw
  // them, so re-probing is provably dry. (measurements: docs/restart_policy.md)
  if (compl_probe_.rearm) compl_probe_.last_upper_limit = kHighsInf;
  // Probe budget trackers; reset per setup by design.
  compl_probe_.setup_time = 0.0;
  compl_probe_.setup_effort = 0.0;
  // CONTRACT: do NOT make this budget cumulative (never-reset).  The
  // post-restart probe pass is load-bearing -- it drives the root
  // complementarity separation to a fixpoint; skipping it leaves the LP at a
  // degenerate vertex where root separation grinds all maxSepaRounds without
  // lifting the bound. (eil33 case: docs/compl_probe.md)
  // The *_time_ timing accumulators are NOT reset here -- they are read via
  // deltas in the [root-timing] block and a mid-eval reset would clobber a
  // live delta.
  compl_probe_.lp.reset();
}

// runSetup's lambda structures for the current (re)presolved model: the
// lambda clean-up when one of its three consumers is on, and the lambda
// probe on a pair model with lambda probing on.
void BranchAndBoundData::buildLambdaStructures() {
  const BeersOptions& lc_options = *mipsolver.options_mip_;
  if (lc_options.bilevel_dual_cleanup ||
      lc_options.bilevel_root_dual_overlay ||
      lc_options.bilevel_user_solution_dual_repair)
    lambda_cleanup_->build(pairModelView());
  else
    // build() is what records why it did not build, so the one path that
    // never calls it has to record its own reason.
    lambda_cleanup_->build_status = LambdaCleanup::BuildStatus::kDisabled;
  if (mipsolver.options_mip_->bilevel_lambda_probing &&
      mipsolver.model_->bilevel_.hasComplementarityPairs())
    lambda_probe_->build(*mipsolver.model_);
}

// With BEERS_SD_ROOT_AGG_DEBUG: the trace of runSetup's domain propagation
// when it proves the model infeasible (the reason, the first domain
// changes and, for a row reason, the row and the first changed column).
void BranchAndBoundData::traceSetupInfeasibility() {
  if (beers::util::beers_env_integer("BEERS_SD_ROOT_AGG_DEBUG", 0) != 0) {
    beers::util::log_printf("[sd-root-agg] debug: runSetup DOMAIN PROPAGATION proved "
                "infeasibility (reason type %d index %d, stack pos %d)\n",
                (int)getDomain().infeasibleReason().type,
                (int)getDomain().infeasibleReason().index,
                (int)getDomain().infeasiblePos());
    const auto& stk = getDomain().getDomainChangeStack();
    for (size_t k = 0; k < stk.size() && k < 8; ++k)
      beers::util::log_printf("[sd-root-agg] debug: domchg[%zu] col %d %s %.12g "
                  "(reason type %d index %d)\n",
                  k, (int)stk[k].column,
                  stk[k].boundtype == HighsBoundType::kLower ? "lb" : "ub",
                  stk[k].boundval,
                  (int)getDomain().domchgReason((HighsInt)k).type,
                  (int)getDomain().domchgReason((HighsInt)k).index);
    if (getDomain().infeasibleReason().type >= -4 &&
        getDomain().infeasibleReason().type <= -3) {
    } else if (!stk.empty()) {
      const auto rsn = getDomain().domchgReason(0);
      if (rsn.type == -3 || rsn.type == -4) {
        const HighsInt row = rsn.index;
        beers::util::log_printf("[sd-root-agg] debug: row %d domain minact %.12g "
                    "maxact %.12g, model lo %.12g up %.12g\n",
                    (int)row, getDomain().getMinActivity(row),
                    getDomain().getMaxActivity(row),
                    mipsolver.model_->row_lower_[row],
                    mipsolver.model_->row_upper_[row]);
        const HighsInt col = stk[0].column;
        beers::util::log_printf("[sd-root-agg] debug: col %d model bounds [%.12g, "
                    "%.12g] domain [%.12g, %.12g]\n",
                    (int)col, mipsolver.model_->col_lower_[col],
                    mipsolver.model_->col_upper_[col],
                    getDomain().col_lower_[col],
                    getDomain().col_upper_[col]);
      }
    }
  }
}

// runSetup's symmetry gate, the bilevel part: whether symmetry detection is
// off for this model whatever runSetup's general gate says.
// Off on complementarity: the symmetry graph does not encode (s,lambda)
// pairs, so detected generators need not map pairs to pairs -- orbital
// fixing derived from them is invalid for the true problem.  The stabilizer
// machinery additionally cannot represent compl branchings
// (continuous-column assert in computeStabilizerOrbits, row indices misread
// as columns for row-active branches).  Pure LP-LP models never reach this
// anyway (no binaries), but a mixed model with binaries AND pairs must not
// run pair-blind symmetry.
// Also off under the capacity-cut guard (Presolver::capacityGuard is
// the presolve side): orbital fixing keeps only some
// optimal points, and its composition with the lazy capacity cuts, which
// hold only at one representative follower dual, is not proven
// (docs/sd_capacity_bound.md, "The capacity cut composed with the
// solver's reductions").  The first setup of a -V run says so.
bool BranchAndBoundData::bilevelRulesOutSymmetry() const {
  const bool capacityGuard =
      !mipsolver.submip &&
      !mipsolver.orig_model_->bilevel_.sd_capbound.links.empty();
  const bool rules_out =
      mipsolver.model_->bilevel_.hasComplementarityPairs() || capacityGuard;
  if (capacityGuard && numRestarts == 0 && beers::util::beers_verbose())
    beers::util::log_printf("[sd-capbound-guard] on: presolve without existence-based "
                "reductions (C5 pair release off), symmetry detection "
                "off\n");
  return rules_out;
}

// runSetup's sentence on the model it sets up, with the complementarity
// pair count: "Solving MIP model with" at the first setup, "Model after
// restart has" after a restart.
void BranchAndBoundData::logSetupModel(const SetupColumnCounts& counts) const {
  // Suppressed at the first setup of a bilevel model: the Presolve row of
  // the KKT model block already reported exactly this model, in the log's
  // one geometry, and this block reports it a third time (after "LP has ..."
  // and the presolve progress lines).  The thread/worker sentence it also
  // carried is configuration -- the Configuration block states the thread
  // count.
  if (numRestarts == 0 && mipsolver.model_->bilevel_.from_bilevel_driver() &&
      !beers::util::beers_verbose())
    return;
  if (numRestarts == 0) {
    highsLogUser(
        mipsolver.options_mip_->log_options, HighsLogType::kInfo,
        // clang-format off
		 "\nSolving MIP model with:\n"
		 "   %" HIGHSINT_FORMAT " row%s\n"
		 "   %" HIGHSINT_FORMAT " col%s ("
		 "%" HIGHSINT_FORMAT" binary, "
		 "%" HIGHSINT_FORMAT " integer, "
		 "%" HIGHSINT_FORMAT" implied int., "
		 "%" HIGHSINT_FORMAT " continuous, "
		 "%" HIGHSINT_FORMAT " domain fixed)\n"
		 "   %" HIGHSINT_FORMAT " nonzero%s\n"
		 "   %" HIGHSINT_FORMAT " complementarity pair%s\n"
		 "   Thread count %" HIGHSINT_FORMAT " (of "
		 "%" HIGHSINT_FORMAT " threads). "
		 "Using %" HIGHSINT_FORMAT " max workers. "
		 "Parallel search %s\n",
        // clang-format on
        mipsolver.numRow(), mipsolver.numRow() == 1 ? "" : "s",
        counts.num_col, counts.num_col == 1 ? "" : "s", counts.num_binary,
        counts.num_general_integer, counts.num_implied_integer,
        counts.num_continuous, counts.num_domain_fixed,
        mipsolver.numNonzero(), mipsolver.numNonzero() == 1 ? "" : "s",
        static_cast<HighsInt>(mipsolver.model_->bilevel_.pairs.size() +
                              mipsolver.model_->bilevel_.row_pairs.size()),
        (mipsolver.model_->bilevel_.pairs.size() +
         mipsolver.model_->bilevel_.row_pairs.size()) == 1
            ? ""
            : "s",
        HighsInt{highs::parallel::num_threads()},
        HighsInt{static_cast<int>(std::thread::hardware_concurrency())},
        mipsolver.getNumTreeWorkers(),
        mipsolver.getMaxNumWorkers() > 1 ? "on" : "off");
  } else {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Model after restart has "
                 // clang-format off
		 "%" HIGHSINT_FORMAT " row%s, "
		 "%" HIGHSINT_FORMAT " col%s ("
		 "%" HIGHSINT_FORMAT " bin., "
		 "%" HIGHSINT_FORMAT " int., "
		 "%" HIGHSINT_FORMAT " impl., "
		 "%" HIGHSINT_FORMAT " cont., "
		 "%" HIGHSINT_FORMAT " dom.fix.), "
		 "%" HIGHSINT_FORMAT " nonzero%s, and "
		 "%" HIGHSINT_FORMAT " complementarity pair%s\n",
                 // clang-format on
                 mipsolver.numRow(), mipsolver.numRow() == 1 ? "" : "s",
                 counts.num_col, counts.num_col == 1 ? "" : "s",
                 counts.num_binary, counts.num_general_integer,
                 counts.num_implied_integer, counts.num_continuous,
                 counts.num_domain_fixed, mipsolver.numNonzero(),
                 mipsolver.numNonzero() == 1 ? "" : "s",
                 static_cast<HighsInt>(
                     mipsolver.model_->bilevel_.pairs.size() +
                     mipsolver.model_->bilevel_.row_pairs.size()),
                 (mipsolver.model_->bilevel_.pairs.size() +
                  mipsolver.model_->bilevel_.row_pairs.size()) == 1
                     ? ""
                     : "s");
  }
}

// Round-exit for template-only rounds of the root separation loop: true
// only when the SD template is the SOLE reason the round ran (the template
// is present, the LP has no fractional integers and no complementarity pair
// is violated under the root cut lane) and the round added no CUT; the loop
// then exits instead of spending the stall allowance.  The check
// is on cut-pool growth, not on rootSeparationRound's ncuts, which also
// counts propagation bound changes -- the root redcost fixpoint yields those
// every round on some instances (xuLarge) and would keep an SD-slack loop
// spinning.  Node separation is unaffected: a root-slack template still
// separates in the tree (hp1/K5030 win via node cuts with zero root cuts),
// and default mode never enters this loop at all, so exiting early only
// converges to default behavior.
bool BranchAndBoundData::templateOnlyRoundAddedNoCut(
    bool hasSdTemplate, HighsInt pool_cuts_before_round) {
  return hasSdTemplate &&
         getCutPool().getNumCuts() == pool_cuts_before_round &&
         getLp().getFractionalIntegers().empty() &&
         !hasViolatedComplementarityPairs();
}

// The count of the bound-based tailing-off exit (rootCutLaneTailedOff):
// consecutive root separation rounds without LP OBJECTIVE improvement.
// A clamped or quasi-infinite LP objective carries no improvement
// signal: on biella1_0_100 the root objective sits pinned at 1e+10 for
// the whole separation phase while the loop's real payoff (propagation
// and conflict content that close the root at ONE node) never touches
// it -- counting those rounds as stalled turned an 8.5s solve into a
// timeout.  Leave the counter untouched there: neither progress nor
// stagnation is observable.
void BranchAndBoundData::countRootBoundStall(HighsInt& bound_stall) const {
  const double bound_improve_tol =
      1e-6 * std::max(1.0, std::fabs(getLp().getObjective()));
  if (std::fabs(getLp().getObjective()) >= 1e9 ||
      std::fabs(rootlpsolobj) >= 1e9)
    ;  // no signal
  else if (getLp().getObjective() > rootlpsolobj + bound_improve_tol)
    bound_stall = 0;
  else
    ++bound_stall;
}

// Bound-based tailing-off exit for the COMPLEMENTARITY root-cut
// configuration: k = 5 consecutive rounds without LP OBJECTIVE improvement
// end root separation, regardless of whether separators still produce cuts.
// The general stall test requires the smoothed DIRECTION progress to stagnate
// as well, and a loop whose cuts keep displacing the vertex without lifting
// the bound resets it every round -- on xuLarge under -C root that ran
// 34-60 rounds with the bound frozen bit-for-bit from round 1 (76s over 23
// instances for zero tree change).  Objective-stagnation ALONE being
// sufficient is standard practice (SCIP separating/maxstallroundsroot,
// default 1; the classic Padberg-Rinaldi tailing-off rule); k = 5 is
// deliberately more patient than SCIP because ncuts here also counts
// propagation bound changes and the SD-template rounds deliver their content
// late on some families.
//
// SCOPE: armed for a bilevel model whenever the root cut lane is on
// (compl_root_cuts_lane: root cuts on, or node cuts off), which includes the
// default -C root; a model the driver did not produce has only the general
// stall test.  When armed, it ends root separation after the round in which
// the fifth consecutive round without objective improvement is counted -- at
// the earliest round 5, as on 2AP05-1 at default settings -- unless an earlier
// exit (no cuts in the round, the general stall test, the round limit) ends
// the loop first.
bool BranchAndBoundData::rootCutLaneTailedOff(HighsInt bound_stall) const {
  constexpr HighsInt bound_stall_k = 5;
  return mipsolver.model_->bilevel_.from_bilevel_driver() &&
         beers::util::compl_root_cuts_lane(*mipsolver.options_mip_) &&
         bound_stall >= bound_stall_k;
}

// BEERS_SEP_TRACE: one line per root separation round (diagnostic only).
void BranchAndBoundData::traceRootSeparationRound(const RootSepaLoop& loop,
                                                  HighsInt ncuts) const {
  static const bool sep_trace =
      beers::util::beers_env_on("BEERS_SEP_TRACE", false);
  if (sep_trace)
    fprintf(stderr,
            "[sep] round=%d obj=%.9g prev=%.9g ncuts=%d stall=%d bound_stall=%d "
            "lpcuts=%d t=%.2f\n",
            (int)loop.nseparounds, getLp().getObjective(), rootlpsolobj,
            (int)ncuts, (int)loop.stall, (int)loop.bound_stall,
            (int)getLp().numRows(), mipsolver.timer_.read());
}
