/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the SD/EF finalization
// of the presolved root model, the root LP seeded from the first LP's
// basis, and the Beers steps of runSetup (the reset of the pair search
// state, the lambda structures and the infeasibility trace).  The forked
// beers/forked/mip/HighsMipSolverData.cpp keeps the upstream members.
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "beers/mip/LambdaCleanup.h"
#include "beers/mip/LambdaProbe.h"
#include "beers/mip/SdRootAggregate.h"
#include "mip/HighsMipSolverData.h"

using namespace beers::mip;

// SD/EF finalization phase (see the header comment): the explicit tail of
// runMipPresolve, so the pipeline reads presolve -> SD/EF finalization ->
// root.
void HighsMipSolverData::finalizeRootModel() {
  // Root SD aggregation, permanent-row delivery (the -R default, with
  // bilevel_sd_root_block=on): derive on the freshly presolved model and
  // append the rows BEFORE runSetup builds any row-indexed structure, so
  // they are ordinary model rows everywhere (node LPs, propagation,
  // conflicts).  Self-gates on the aggregate_root template and fires once
  // per solve (sd_root_agg_rows_done); the root cut-path delivery in
  // evaluateRootNode is the fallback when this did not run.
  if (mipsolver.modelstatus_ == HighsModelStatus::kNotset)
    addSdRootAggregateModelRows(*this);
}

bool HighsMipSolverData::seedRootLpFromFirstLp() {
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
  // yardstick for the root LP's cost (issue #46).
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
void HighsMipSolverData::resetComplementaritySetupState() {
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
  // lifting the bound. (eil33 history: docs/compl_probe.md)
  // The *_time_ timing accumulators are NOT reset here -- they are read via
  // deltas in the [root-timing] block and a mid-eval reset would clobber a
  // live delta.
  compl_probe_.lp.reset();
}

// runSetup's lambda structures for the current (re)presolved model: the
// lambda clean-up when one of its three consumers is on, and the lambda
// probe on a pair model with lambda probing on.
void HighsMipSolverData::buildLambdaStructures() {
  const HighsOptions& lc_options = *mipsolver.options_mip_;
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
void HighsMipSolverData::traceSetupInfeasibility() {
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
