// -----------------------------------------------------------------------------
/// @file
/// @brief  PadmDriver bodies (see padm_driver.h): the bounds and
///         integrality a PADM instance takes from the KKT model, instance
///         build, options, the root and lane runs, the node run and its
///         scaffold.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------


#include <beers/core/padm_driver.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <atomic>
#include <exception>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <beers/util/env_flag.hpp>
#include <beers/data/model_ops.h>
#include <beers/padm/padm_reformulation.h>
#include <beers/padm/padm_heuristic.h>
#include "beers/util/det_effort.hpp"

namespace beers
{
  namespace core
  {
      namespace
      {
        // CENSUS #461 (archive branch): BEERS_PADM_SUBSOLVE_TRACE adds
        // print-only lines on PADM admission and runs.
        bool
        census461_on()
        {
          static const bool on =
            std::getenv("BEERS_PADM_SUBSOLVE_TRACE") != nullptr;
          return on;
        }

        void
        census461_admit(const char* site, const char* row, bool point,
                        const HeuristicLedger& l,
                        const HeuristicLedger::Grant& g)
        {
          if (!census461_on())
            return;
          std::fprintf(stderr,
                       "[padm-admit] site=%s row=%s point=%d acct=%c "
                       "admitted=%d cap=%.6g pleft=%.6g nleft=%.6g "
                       "pspent=%.6g nspent=%.6g W=%.6g tree=%d\n",
                       site, row, int(point),
                       g.account == HeuristicLedger::Account::kN ? 'N' : 'P',
                       int(g.admitted), double(g.cap),
                       double(l.left(HeuristicLedger::Account::kP)),
                       double(l.left(HeuristicLedger::Account::kN)),
                       double(l.spent(HeuristicLedger::Account::kP)),
                       double(l.spent(HeuristicLedger::Account::kN)),
                       double(l.work()), int(l.in_tree()));
        }
        // Why a PADM run ended, for the heuristics report: the progress
        // probe (no alternation closed within its ticks), the run's tick
        // budget -- inside a block solve (`clamped`: the solve was cut at
        // the clamp) or between solves -- the wall deadline, or the run's
        // own end (converged, penalty or iteration limit, infeasible, a
        // stop request, a failed sub-solve).
        MipHeuristicTally::Stop
        padm_stop(const beers::padm_heuristic::PadmHeuristic& p,
                  const beers::padm_heuristic::PadmHeuristic::Options& o,
                  bool clamped)
        {
          using P = beers::padm_heuristic::PadmHeuristic;
          if (o.probe_tick_limit() > 0.0 && p.iteration() == 0
              && p.status_code()
                   == ::beers::padm_heuristic::StatusCode::MAX_ITER_REACHED
              && p.ticks_used() > o.probe_tick_limit())
            return MipHeuristicTally::kProbe;
          if (p.stop_limit() == P::StopLimit::TICKS)
            return clamped ? MipHeuristicTally::kClamp
                           : MipHeuristicTally::kAllowance;
          if (p.stop_limit() == P::StopLimit::WALL)
            return MipHeuristicTally::kDeadline;
          return MipHeuristicTally::kOwn;
        }
      }

      std::vector<PadmDriver::Index>
      PadmDriver::certified_integer_primal_cols() const
      {
        std::vector<Index> cols;
        const HighsLp& lp = v_.model.getLp();
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < v_.data.num_primal_vars; ++j)
          if (lp.integrality_[j] != HighsVarType::kContinuous)
            cols.push_back(j);
        return cols;
      }

      void
      PadmDriver::apply_padm_integrality(PadmProblem& p) const
      {
        const std::vector<Index> cols = certified_integer_primal_cols();
        if (!cols.empty())
          p.impose_integrality(cols);
      }

      void
      PadmDriver::padm_dual_bound_snapshot(RealVector& lb,
                                           RealVector& ub) const
      {
        const Index n_duals = v_.data.num_ll_duals();
        lb.assign(n_duals, Real(0));
        ub.assign(n_duals, Real(0));
        for (Index k = 0; k < n_duals; ++k)
          {
            const Index col = v_.first_dual_var_idx + k;
            lb[k] = facts_.eff_lb(v_.model, col);
            ub[k] = facts_.eff_ub(v_.model, col);
          }
      }

      void
      PadmDriver::padm_primal_bound_snapshot(RealVector& lb,
                                             RealVector& ub) const
      {
        lb.clear();
        ub.clear();
        if (facts_.eff_lb_.empty()) return;
        const Index n = v_.data.num_primal_vars;
        lb.assign(facts_.eff_lb_.begin(), facts_.eff_lb_.begin() + n);
        ub.assign(facts_.eff_ub_.begin(), facts_.eff_ub_.begin() + n);
      }

      void
      PadmDriver::restrict_padm_duals(PadmProblem& p, const RealVector& lb,
                                      const RealVector& ub,
                                      std::size_t num_pinned)
      {
        const Count n = p.restrict_dual_columns(lb, ub);
        // stderr: stays out of the B&B log on stdout.
        if (n > 0 && ::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          std::cerr << "[padm-dbg] adopted " << n << " of " << lb.size()
                    << " KKT dual column bound(s) in the 2nd block ("
                    << num_pinned
                    << " of them LL-presolve zero pins)\n";
      }

      void
      PadmDriver::apply_padm_dual_bounds(PadmProblem& p) const
      {
        RealVector lb, ub;
        padm_dual_bound_snapshot(lb, ub);
        restrict_padm_duals(p, lb, ub, v_.ll_presolve.pinned_dual_ids().size());
      }

      PadmDriver::PadmBuildInputs
      PadmDriver::padm_build_inputs() const
      {
        PadmBuildInputs in;
        in.int_cols = certified_integer_primal_cols();
        padm_dual_bound_snapshot(in.dual_lb, in.dual_ub);
        in.num_pinned = v_.ll_presolve.pinned_dual_ids().size();
        padm_primal_bound_snapshot(in.primal_lb, in.primal_ub);
        return in;
      }

      std::unique_ptr<PadmDriver::PadmProblem>
      PadmDriver::build_padm_instance(IntValue threads,
                                      const PadmBuildInputs* in) const
      {
        std::unique_ptr<PadmProblem> p(
          new PadmProblem(v_.data));
        // Output stays OFF regardless of -V.  -V is the HOST solve's
        // verbosity; PADM's two block LPs are internal machinery re-solved
        // once per ADM iteration, so forwarding it printed a full HiGHS
        // solve banner per iteration per block.  Measured: on
        // ctg-paper-defaults-R the single log for exp-1-500-5-5_50_50
        // reached 37 MB, 65205 copies of "Solving LP with useful basis so
        // presolve not used" -- `-V` runs averaged 64.8 MB/run against
        // 3.5 MB without it, 84% of the whole results archive.  PADM block
        // logging keeps its own dedicated opt-in, BEERS_PADM_SOLVER_LOG, which
        // build_models() applies after this call and so still wins.
        p->configure_models(threads, false);
        // The LPs inside a block solve go to the solver the host's simplex
        // solver controls select, as the host's own LPs do.
        p->set_solver_controls(
          simplex_solver_controls(v_.features));
        p->build_models();
        if (!in)
          {
            apply_padm_integrality(*p);
            apply_padm_dual_bounds(*p);
            RealVector plb, pub;
            padm_primal_bound_snapshot(plb, pub);
            if (!plb.empty()) p->restrict_primal_columns(plb, pub);
            return p;
          }
        if (!in->int_cols.empty())
          p->impose_integrality(in->int_cols);
        restrict_padm_duals(*p, in->dual_lb, in->dual_ub, in->num_pinned);
        if (!in->primal_lb.empty())
          p->restrict_primal_columns(in->primal_lb, in->primal_ub);
        return p;
      }

      void
      PadmDriver::ensure_padm_problem()
      {
        if (padm_.problem) return;
        // same thread count as the host solve: HiGHS has one global thread
        // scheduler and a mismatching LP solve breaks later ones
        padm_.problem = build_padm_instance(
          IntValue(options_.padm_root.threads), nullptr);
      }

      PadmDriver::Real
      PadmDriver::padm_penalty_auto() const
      {
        Real ul_scale = Real(0);
        for (Count p = 0; p < v_.data.cu.num_nonzeros(); ++p)
          ul_scale = std::max(ul_scale, std::fabs(v_.data.cu.value(p)));
        for (Count p = 0; p < v_.data.du.num_nonzeros(); ++p)
          ul_scale = std::max(ul_scale, std::fabs(v_.data.du.value(p)));
        Real ll_scale = Real(0);
        for (Count p = 0; p < v_.data.dl.num_nonzeros(); ++p)
          ll_scale = std::max(ll_scale, std::fabs(v_.data.dl.value(p)));
        return Real(64) * std::max(Real(1), ul_scale)
          / std::max(Real(1), ll_scale);
      }

      PadmDriver::PadmPenalty
      PadmDriver::padm_penalty(bool scale_aware) const
      {
        PadmPenalty pen;
        pen.user = options_.padm_root.initial_penalty > Real(0);
        pen.fallback = pen.user ? Real(0) : padm_penalty_auto();
        pen.open = pen.user ? options_.padm_root.initial_penalty
                            : (scale_aware ? pen.fallback : Real(1));
        return pen;
      }

      PadmDriver::PadmSolver::Options
      PadmDriver::padm_root_options(Real time_cap, Real wall_cap,
                                    Real penalty0) const
      {
        // Deterministic budget denomination (BEERS_DETERMINISTIC, default on):
        // the BUDGET is time_cap converted to synthetic ticks, and the
        // wall-clock limit is only the truncate-only OUTER deadline of the
        // solve (remaining -t budget), exactly like the node-level PADM run.
        // Handing time_cap itself to .time_limit made padm-root a race: on
        // a machine slower than the tick calibration the wall stop fires
        // first, and whether the run lands its feasible point before the
        // deadline depends on load / binary code layout (measured flip:
        // xuLarge1000-1, 119 vs 557 B&B nodes).
        const double budget_ticks = det_effort()
          ? double(time_cap) * det_ticks_per_sec()
          : 0.0;

        // Progress probe: abort a run that has closed ZERO ADM alternations.
        // 0.4 of what PADM is about to be given, AND an absolute ceiling --
        // the fraction alone is the wrong shape.
        //
        // The fraction was 0.25 while PADM work counted only factor ticks.
        // Since 2026-11 the measure also charges PRICE/CHUZC/CHUZR scan work
        // (the block clock of the block LPs), so a policy second is a wall second on
        // scan-heavy blocks too, and 0.25 no longer bought the wall the
        // probe was sized for: nursesched-sprint02_0_100's first
        // alternation (a 3523 x 10250 1st block, 15450 iterations) was cut
        // and root PADM lost 1089.5 / 1090.5 (B&B 5.2x).  A panel
        // (-t 300, seeds 0-4, both orders, fractions 0.25/0.33/0.4/0.5):
        // 0.33 restores 3 of 4 sprint02 seeds, 0.4 all of them (nodes
        // 1/1/286/1/176, the branch before), and on every espresso
        // instance whose root probe fires (air04-0.1, co-100, irp,
        // mushroom-best, neos-950242, nexp-150-20-8-5,
        // nursesched-medium-hint03, supportcase6, plus jarama) 0.4 changes
        // no incumbent (B&B 0.98-1.01, nodes 0.97-1.01); the dead runs pay
        // 1.0-2.0 s more wall.  (docs/determinism.md)
        //
        // The question the probe asks is "has the first alternation closed",
        // i.e. have two block LPs been solved.  That is a property of the
        // MODEL, not of the budget: no amount of extra allowance makes a
        // first alternation appear, and the cost of waiting for one is
        // absolute.  With the budget a fraction of the pool, the probe grew
        // with the pool and the dead runs got proportionally more expensive.
        // MEASURED on neos-5104907-jarama_0_100 (-t 300, second PADM block =
        // 672266 dual columns): iters=0 penalty_updates=0
        // improvement_rounds=0 either way -- 4.37 s from a small pool, 49.29 s
        // from a large one.  Identical verdict, 11x the price, and the new
        // soft pool would have made every large-budget run pay it.
        //
        // The ceiling only ever binds where the fraction was going to exceed
        // it, so on every instance whose old probe was under 10 s this is
        // bit-identical.  BEERS_PADM_PROBE=0 disarms the probe.
        const Real probe_frac =
          Real(::beers::util::beers_env_number("BEERS_PADM_PROBE", 0.4));
        constexpr Real probe_max = Real(10);
        const Real probe_secs = std::min(probe_frac * time_cap, probe_max);
        const double probe_ticks = probe_frac > Real(0)
          ? double(probe_secs) * det_ticks_per_sec()
          : 0.0;

        PadmSolver::Options padm_options;
        padm_options
          .time_limit(wall_cap)
          .tick_limit(budget_ticks)
          .max_iteration(IntValue(options_.padm_root.max_iteration))
          .initial_penalty_param(penalty0)
          .terminate_first_feasible(options_.padm_root.mode == 1)
          .objective_cut(options_.padm_root.mode == 3)
          // bounding is the B&B host's job
          .compute_hpr_bound(false)
          .probe_tick_limit(probe_ticks)
          // the fork's addIncumbent tests each pair side against the MIP
          // feasibility tolerance, so only near-exact KKT points survive
          .strong_duality_error_tol(Real(1e-8));
        return padm_options;
      }

      HeurCandidate
      PadmDriver::padm_run_root(const HighsCallbackOutput* data_out,
                    Real& pass_best, const GreedySeed* greedy_seed,
                    const char* tag,
                    const char* row,
                    bool alt_seed)
      {
        HeuristicResults::HeurRunning live_mark(results_, "PADM");
        HeurCandidate cand;
        cand.tag = tag;
        cand.producer = HeurCandidate::Producer::kPadm;
        if (Dimension(data_out->mip_solution.size()) != ::beers::util::hgs_num_vars(v_.model))
          return cand;  // no root point available
        const bool had_point = facts_.point_in_hand(data_out->mip_primal_bound);
        // The ledger's admission: the account decides the cap (no per-call
        // cap of PADM's own); a run on the no-point account continues on
        // the point account once it holds a point.
        const HeuristicLedger::Grant grant = budget_.ledger.admit(
          had_point, options_.limits.padm_floor, std::numeric_limits<Real>::infinity());
        census461_admit("root", row, had_point, budget_.ledger, grant);
        if (!grant.admitted)
          {
            results_.tally_skip(row, MipHeuristicTally::kLedger);
            return cand;
          }

        RealVector root_primals(v_.data.num_primal_vars);
        for (Index v = 0; v < v_.data.num_primal_vars; ++v)
          root_primals[v] = data_out->mip_solution[v];

        // Penalty policy: the root run OPENS LOW (standalone value 1, better
        // basins) and keeps the scale-aware value as the stall fallback; a
        // user -Q value pins both.  The scale-aware value buys fast
        // feasibility at the cost of freezing the first basin.
        // (2026-08-09 measurements: docs/heuristics.md)
        const PadmPenalty pen = padm_penalty(false);
        const bool user_penalty = pen.user;
        const Real penalty_auto = pen.fallback;
        const Real penalty0 = pen.open;
        // Node runs keep the scale-aware start: node LP re-seeds are
        // genuinely near-complementary, where the low-penalty ramp would
        // only stall.
        padm_.padm_penalty0_ = padm_penalty(true).open;

        // A library caller's -P time limit is the run's own cap.
        Real time_cap = options_.padm_root.time_limit > Real(0)
          ? std::min(grant.cap, options_.padm_root.time_limit) : grant.cap;
        time_cap = budget_.heur_budget(time_cap, options_.limits.padm_floor, data_out);
        const Real point_cap =
          grant.account == HeuristicLedger::Account::kN ? grant.p_left
                                                        : Real(-1);

        PadmRunSpec spec;
        spec.time_cap = time_cap;
        // LIVE wall, not the callback-entry snapshot: PADM is engine #2 or
        // later, so a cap built from d->running_time would be counted from a
        // clock that stopped before the engines ahead of it ran.
        spec.wall_anchor = std::chrono::steady_clock::now();
        spec.wall_left = budget_.wall_left(data_out);
        spec.wall_cap = det_effort() ? std::max(Real(0), spec.wall_left)
                                     : time_cap;
        spec.effort_left = budget_.bnb_time_left(data_out);
        spec.penalty0 = penalty0;
        spec.penalty_auto = penalty_auto;
        spec.rescue = !user_penalty;
        spec.threads = IntValue(options_.padm_root.threads);
        // Deterministic mode: the budget binds INSIDE a block solve, as on
        // the lanes and node PADM.  The terminator judges the tick budget
        // only between solves, and the wall limit here is the -t deadline,
        // so one block solve could run to the deadline.  neos-1337307_0_100
        // seeds 1 and 2: after four penalty updates the 1st block (a primal
        // re-solve on costs up to 2e10) stalled 451715 iterations, 298 s of
        // the 300 s, charged 178 s against a 15 s pool.  Clamped at 1x the
        // remaining budget it stops at 15.0 s of work (26 s of wall).  A
        // solve that finishes inside the budget finishes exactly as before;
        // only a solve that crosses it is cut, where the run was over
        // budget anyway.  (docs/determinism.md, "Root-PADM work budget")
        spec.clamp_every = det_effort();
        // The no-point account buys a first point, not the improvement
        // rounds after it (docs/heuristics.md, "PADM with MIP blocks"): once
        // the run holds a point it continues on the point account.
        spec.point_cap = point_cap;

        const auto padm_t0 = std::chrono::steady_clock::now();

        // persistent: the value-function cut loop may have built the
        // instance already, and node runs re-invoke PADM on it, so all
        // later solves warm-start off the existing bases
        ensure_padm_problem();
        // greedy-first: a bilevel feasible point already exists, so PADM
        // starts in improvement mode -- seeded at that point and with the
        // 1st model cut below its value.  Folding it into the pass best
        // makes later improvement rounds cut against it too.
        const bool seeded = greedy_seed != nullptr;
        const Real greedy_cut_rhs = seeded
          ? greedy_seed->obj
              - Real(1e-4) * std::max(Real(1), std::fabs(greedy_seed->obj))
          : Real(0);
        if (seeded)
          {
            padm_.problem->add_or_update_objective_cut(
              greedy_cut_rhs);
            pass_best = std::min(pass_best, greedy_seed->obj);
          }
        // PADM (alt) runs on the same persistent instance, which carries both
        // blocks' bases.  Inheriting the main run's END state coupled the
        // alternate seed to however the main run finished (changing
        // the main run's stall tail moved OR30x250-0.25_9's alt point on 3
        // of 5 seeds).  The main run records its state after its first ADM
        // iteration, and the alternate seed starts from that record: a fixed,
        // deterministic point that nothing later in the main run reads into.
        // Without a record (the main run did not complete an iteration) the
        // instance keeps its own bases, as before.  The objective cut row
        // and its rhs stay as the main run left them: the rhs moves only
        // when a point is found.  (docs/heuristics.md, "PADM (alt) warm
        // start")
        if (alt_seed)
          {
            const bool installed =
              padm_.problem->restore_warm_state();
            if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
              std::cerr << "[padm-alt-warm] installed=" << installed << "\n";
          }
        else
          {
            padm_.problem->drop_warm_state();
            spec.record_warm = true;
          }
        // Primal seed: the root (x, y), opening with the 2nd problem, as the
        // standalone PADM does.
        spec.seed = seeded ? &greedy_seed->xy : &root_primals;
        spec.seed_first = true;
        spec.cut = seeded;
        spec.cut_rhs = greedy_cut_rhs;

        PadmRunResult res =
          padm_run_core(padm_.problem, spec, pass_best, padm_t0);
        cand.secs = res.secs;
        cand.effort = res.effort;
        // res.effort is the run's charge in either mode (padm_run_core:
        // ticks under BEERS_DETERMINISTIC, wall seconds otherwise).
        const Real to_n = charge_ledger(grant, res.effort, res.effort_at_point);
        if (res.gave_up)
          {
            results_.record_heur_result({row, false, Real(0), res.secs});
            results_.tally_run(row, res.effort, res.secs, false,
                               MipHeuristicTally::kOwn, had_point,
                               MipHeuristicTally::kLedger, to_n);
            return cand;
          }

        results_.record_heur_result(
          {row, res.found, res.found ? res.obj : Real(0), res.secs});
        // The stall rescue on its own row: the first attempt ended on the
        // penalty stall (its own rule) and the rescue took the rest.
        if (res.rescued)
          {
            // The run's point stays on the run's row, where the injection
            // books its acceptance.
            const Real first = res.effort - res.rescue_effort;
            const Real first_n = std::min(to_n, first);
            results_.tally_run(row, first, res.secs - res.rescue_secs,
                               res.found, MipHeuristicTally::kOwn, had_point,
                               MipHeuristicTally::kLedger, first_n);
            results_.tally_run("padm-rescue", res.rescue_effort,
                               res.rescue_secs, false, res.stop,
                               had_point, MipHeuristicTally::kLedger,
                               to_n - first_n);
          }
        else
          results_.tally_run(row, res.effort, res.secs, res.found,
                             res.stop, had_point,
                             MipHeuristicTally::kLedger, to_n);
        if (!res.found)
          return cand;
        cand.found = true;
        cand.obj   = res.obj;
        cand.xy    = std::move(res.xy);
        cand.duals = std::move(res.duals);
        return cand;
      }

      PadmDriver::Real
      PadmDriver::charge_ledger(const HeuristicLedger::Grant& grant,
                                Real effort, Real effort_at_point)
      {
        // A run on the no-point account that found a point: the effort up
        // to that point on N, the rest on P.
        if (grant.account == HeuristicLedger::Account::kN
            && effort_at_point >= Real(0))
          {
            const Real to_n = std::min(effort, effort_at_point);
            budget_.ledger.charge_split(to_n, effort - to_n);
            return to_n;
          }
        budget_.ledger.charge(grant, effort);
        return grant.account == HeuristicLedger::Account::kN ? effort
                                                             : Real(0);
      }

      PadmDriver::PadmRunResult
      PadmDriver::padm_run_core(std::unique_ptr<PadmProblem>& slot,
                                PadmRunSpec spec, Real& pass_best,
                                std::chrono::steady_clock::time_point t0)
      {
        PadmRunResult res;
        const Index n_duals = v_.data.num_ll_duals();
        const auto since = [](std::chrono::steady_clock::time_point a) {
          return std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - a).count();
        };
        // the retry constructs a fresh solver (PadmHeuristic::reset runs
        // only in the constructor -- a second solve() on the same object
        // would inherit the stall counters that caused the give-up)
        std::unique_ptr<PadmSolver> padm_up(new PadmSolver(*slot));
        if (census461_on())
          std::fprintf(stderr,
                       "[padm-run] start dbg=%s mip_1st=%d time_cap=%.6g "
                       "point_cap=%.6g clamp_every=%d\n",
                       spec.dbg.empty() ? "node" : spec.dbg.c_str(),
                       int(slot->first_block_is_mip()), double(spec.time_cap),
                       double(spec.point_cap), int(spec.clamp_every));
        // Deterministic work of this call for the effort: the PADM
        // instance's cumulative simplex ticks, carried across the stall
        // rescue's rebuild of the instance, or the run's own ticks_used()
        // (spec.effort_from_run_ticks).
        double padm_ticks = 0.0;
        double padm_ticks0 = slot->synthetic_ticks();
        // Block solves cut at the clamp, across the rescue's rebuild.
        long long clamp_hits = 0;
        long long clamp_hits0 = slot->clamp_hits();
        const auto padm_effort = [&](Real wall_secs) {
          const double t = spec.effort_from_run_ticks
            ? padm_up->ticks_used()
            : padm_ticks + (slot->synthetic_ticks() - padm_ticks0);
          return det_effort() ? Real(t / det_ticks_per_sec()) : wall_secs;
        };
        PadmSolver::Options padm_options =
          padm_root_options(spec.time_cap, spec.wall_cap, spec.penalty0);
        if (spec.max_iteration >= 0)
          padm_options.max_iteration(spec.max_iteration);
        if (!spec.mode_switches)
          padm_options.terminate_first_feasible(false).objective_cut(false);
        if (!spec.probe)
          padm_options.probe_tick_limit(0.0);
        padm_options.clamp_every_solve(spec.clamp_every)
          .clamp_factor(spec.clamp_factor)
          .record_warm_state(spec.record_warm);
        // A run admitted on the ledger's no-point account continues on what
        // the point account has left once it holds a point (every block
        // type, both modes).
        if (spec.point_cap >= Real(0))
          {
            if (det_effort())
              padm_options.point_tick_limit(
                std::max(1.0, double(spec.point_cap) * det_ticks_per_sec()));
            else
              padm_options.point_time_limit(
                std::max(1e-6, double(spec.point_cap)));
          }
        // Effort before the current attempt (the stall rescue's starts
        // after the first one), for the effort at the run's first point.
        Real attempt_effort0 = Real(0);
        const auto padm_attempt = [&](PadmSolver& p) {
          p.set_external_incumbent(pass_best);
          if (spec.seed_first)
            p.warmstart_1st(*spec.seed);
          else
            p.warmstart_2nd(*spec.seed);
          p.solve(padm_options);
        };
        // Fold this run's best into the pass best -- also on the give-up
        // path: a run that found a point and then threw has still found it.
        const auto note_pass_best = [&] {
          if (padm_up->best_upper_bound() < Real(1e40))
            pass_best = std::min(pass_best, padm_up->best_upper_bound());
        };
        const auto padm_giveup = [&] {
          note_pass_best();
          res.gave_up = true;
          res.secs = since(t0);
          res.effort = padm_effort(res.secs);
          res.ticks_used = padm_up->ticks_used();
          if (census461_on())
            std::fprintf(stderr,
                         "[padm-run] end gave_up=1 effort=%.6g secs=%.6g\n",
                         double(res.effort), double(res.secs));
          return res;
        };
        try
          {
            padm_attempt(*padm_up);
            // Low-open stall fallback: rerun once from the scale-aware start
            // when the low open gave up in the MAX_PENALTY_PARAM_REACHED
            // stall -- the case this rescue exists for.  A TIME-OUT is
            // excluded: `best_upper_bound() >= 1e40` alone cannot tell the two
            // apart, and on a model too large to complete a single ADM
            // iteration inside the cap the rescue rebuilds the whole PADM
            // instance and burns a second full cap for nothing.
            // (measurements: docs/heuristics.md)
            if (spec.rescue && padm_up->best_upper_bound() >= Real(1e40) &&
                padm_up->status_code() ==
                  ::beers::padm_heuristic::StatusCode::
                    MAX_PENALTY_PARAM_REACHED)
              {
                // The failed attempt poisoned the instance (re-solving on it
                // reproduces the stall or hits numerical trouble), so rebuild
                // the problem outright; the rescue gets the FULL original
                // cap, clamped against the remaining B&B budget.  On the
                // persistent instance the rebuild also hands node-level PADM
                // a clean instance.  (measured dead ends: docs/heuristics.md)
                const Real elapsed = since(t0);
                // A lane (clamp_every) has ONE tick budget: the rescue gets
                // what the first attempt left of it, in ticks, so whether
                // and how long it runs never depends on the wall.
                const Real rescue_cap = (spec.clamp_every || det_effort())
                  ? spec.time_cap - padm_effort(elapsed)
                  : std::min(spec.time_cap, spec.effort_left - elapsed);
                if (::beers::util::beers_env_on("BEERS_PADM_DEBUG",
                                                       false))
                  std::cerr << "[" << spec.dbg << "] stall give-up detected after "
                            << elapsed << "s, rescue at penalty="
                            << spec.penalty_auto << " cap=" << rescue_cap << "s\n";
                // The gate is in effort (ticks under BEERS_DETERMINISTIC),
                // never in wall: a lane's wall safety net covers the rescue
                // too, and a rescue it cuts is dropped with the lane.
                if (rescue_cap >= Real(1))
                  {
                    // Build the replacement instance locally and only adopt
                    // it once fully built: if the rebuild throws, the old
                    // instance must stay valid rather than end up null
                    // (else node-level PADM is silently disabled).
                    std::unique_ptr<PadmProblem> fresh =
                      build_padm_instance(spec.threads, spec.build);
                    fresh->set_stop_flag(spec.stop);
                    // The rebuild counts against the lane's wall cap (+inf
                    // on the serial path, where the min is a no-op): take
                    // what is left AFTER it, so the rescue cannot overrun
                    // the cap by the build time.
                    const Real run_wall_left =
                      std::max(Real(0), spec.run_wall_cap - since(t0));
                    // same denomination as the first attempt: budget in
                    // ticks (det mode), wall stays the outer deadline
                    const Real wall_left_now =
                      spec.wall_left - since(spec.wall_anchor);
                    padm_options
                      .initial_penalty_param(spec.penalty_auto)
                      .time_limit(std::min(run_wall_left, det_effort()
                        ? std::max(Real(0), wall_left_now)
                        : rescue_cap))
                      .tick_limit(det_effort()
                        ? double(rescue_cap) * det_ticks_per_sec()
                        : 0.0);
                    // the rebuild drops the greedy-first cut with the old
                    // instance; re-arm it or the rescue searches the uncut
                    // HPR and can only re-find the seeded point
                    if (spec.cut)
                      fresh->add_or_update_objective_cut(spec.cut_rhs);
                    padm_ticks += slot->synthetic_ticks() - padm_ticks0;
                    padm_ticks0 = fresh->synthetic_ticks();
                    clamp_hits += slot->clamp_hits() - clamp_hits0;
                    clamp_hits0 = fresh->clamp_hits();
                    slot = std::move(fresh);
                    padm_up.reset(new PadmSolver(*slot));
                    const Real rescue_secs0 = since(t0);
                    const Real rescue_effort0 = padm_effort(rescue_secs0);
                    attempt_effort0 = rescue_effort0;
                    res.rescued = true;
                    if (census461_on())
                      std::fprintf(stderr, "[padm-run] rescue\n");
                    padm_attempt(*padm_up);
                    res.rescue_secs = since(t0) - rescue_secs0;
                    res.rescue_effort =
                      padm_effort(since(t0)) - rescue_effort0;
                  }
              }
          }
        catch (const beers::util::DefaultException&)
          {
            return padm_giveup();
          }
        catch (const std::exception&)
          {
            return padm_giveup();
          }
        note_pass_best();
        PadmSolver& padm = *padm_up;
        if (!spec.dbg.empty()
            && ::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          std::cerr << "[" << spec.dbg << "] iters=" << padm.iteration()
                    << " penalty_updates=" << padm.penalty_updates()
                    << " improvement_rounds=" << padm.improvement_rounds()
                    << " exit=" << PadmSolver::exit_msg(padm.status_code())
                    << " limit=" << PadmSolver::stop_limit_name(padm.stop_limit())
                    << " ticks_used=" << padm.ticks_used()
                    << " tick_limit=" << padm_options.tick_limit()
                    << " clamp=" << (padm_options.clamp_every_solve()
                                     ? padm_options.clamp_factor() : 0.0)
                    << "x wall=" << since(t0)
                    << " confirmations_skipped=" << padm.confirmations_skipped()
                    << "\n";

        res.secs = since(t0);
        res.effort = padm_effort(res.secs);
        RealVector xy = padm.primal_solution();
        RealVector duals = padm.incumbent_solution_2nd();
        res.wall_cut =
          padm.stop_limit() == PadmSolver::StopLimit::WALL;
        res.clamp_hits = clamp_hits + (slot->clamp_hits() - clamp_hits0);
        res.stop = padm_stop(padm, padm_options, res.clamp_hits > 0);
        res.iterations = padm.iteration();
        res.penalty_updates = padm.penalty_updates();
        res.confirmations_skipped = padm.confirmations_skipped();
        res.status = padm.status_code();
        res.limit = padm.stop_limit();
        res.best = padm.best_upper_bound();
        res.ticks_used = padm.ticks_used();
        res.found = padm.best_upper_bound() < Real(1e40)
          && Index(xy.size()) >= v_.data.num_primal_vars
          && Index(duals.size()) == n_duals;
        if (padm.ticks_at_first_point() >= 0.0)
          res.effort_at_point = attempt_effort0
            + (det_effort()
                 ? Real(padm.ticks_at_first_point() / det_ticks_per_sec())
                 : Real(padm.secs_at_first_point()));
        if (census461_on())
          std::fprintf(stderr,
                       "[padm-run] end gave_up=0 iters=%lld pupd=%lld "
                       "rounds=%lld status=%d pre=%d stalled=%d pen=%.6g limit=%s stop=%d found=%d "
                       "effort=%.6g effort_at_point=%.6g secs=%.6g "
                       "clamp_hits=%lld rescued=%d best=%.10g skipped=%lld\n",
                       (long long)padm.iteration(),
                       (long long)padm.penalty_updates(),
                       (long long)padm.improvement_rounds(),
                       int(padm.status_code()),
                       int(padm.status_pre_tail()), int(padm.stalled_out()),
                       double(padm.penalty_parameter()),
                       PadmSolver::stop_limit_name(padm.stop_limit()),
                       int(res.stop), int(res.found), double(res.effort),
                       double(res.effort_at_point), double(res.secs),
                       (long long)res.clamp_hits, int(res.rescued),
                       double(res.best),
                       (long long)padm.confirmations_skipped());
        if (!res.found)
          return res;
        res.obj   = padm.best_upper_bound();
        res.xy    = std::move(xy);
        res.duals = std::move(duals);
        return res;
      }

      PadmDriver::PadmLaneSpec
      PadmDriver::padm_lane_spec(const HighsCallbackOutput* data_out,
                                 bool point_in_hand,
                                 bool seed_duals, bool scale_aware,
                                 const char* tag,
                                 const std::atomic<bool>* stop,
                                 const RealVector& root_point,
                                 const PadmBuildInputs& build) const
      {
        PadmLaneSpec L;
        L.seed_duals = seed_duals;
        L.scale_aware = scale_aware;
        L.tag = tag;
        L.root_point = &root_point;
        // The ledger's admission at launch: the account left now, clamped
        // like every engine to the effort and wall left.  The lanes run
        // beside the serial chain and are charged at the join, so the chain
        // does not see their charges before it (docs/heuristics.md, "The
        // heuristic ledger").
        L.grant = budget_.ledger.admit(
          point_in_hand, options_.limits.padm_floor, std::numeric_limits<Real>::infinity());
        Real cap = L.grant.cap;
        if (options_.padm_root.time_limit > Real(0))
          cap = std::min(cap, options_.padm_root.time_limit);
        L.time_cap = budget_.heur_budget(cap, options_.limits.padm_floor, data_out);
        L.effort_left = budget_.bnb_time_left(data_out);
        L.wall_anchor = std::chrono::steady_clock::now();
        L.wall_left = budget_.wall_left(data_out);
        L.build = &build;
        L.stop = stop;
        return L;
      }

      HeurCandidate
      PadmDriver::padm_run_lane(const PadmLaneSpec& L)
      {
        HeuristicResults::HeurRunning live_mark(results_, "PADM");
        HeurCandidate cand;
        cand.tag = L.tag;
        cand.producer = HeurCandidate::Producer::kPadm;
        const auto t0 = std::chrono::steady_clock::now();
        const auto since_t0 = [&] {
          return std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - t0).count();
        };
        // Everything below may throw -- a bad_alloc building the instance
        // on a large model included.  A lane that fails yields no
        // candidate; it never unwinds into the pass that joins it.
        try
          {
            // fresh thread: threads = 1 is this thread's own scheduler
            std::unique_ptr<PadmProblem> problem =
              build_padm_instance(IntValue(1), L.build);
            problem->set_stop_flag(L.stop);
            if (!problem->stop_requested())
              {
                const Index n_duals = v_.data.num_ll_duals();
                const bool seed_first = !L.seed_duals;
                const RealVector& root = *L.root_point;
                RealVector seed;
                if (seed_first)
                  seed.assign(root.begin(),
                              root.begin() + v_.data.num_primal_vars);
                else
                  seed.assign(root.begin() + v_.first_dual_var_idx,
                              root.begin() + v_.first_dual_var_idx + n_duals);

                const bool scale_aware = L.scale_aware;
                const PadmPenalty pen = padm_penalty(scale_aware);
                const bool user_penalty = pen.user;
                PadmRunSpec spec;
                spec.seed = &seed;
                spec.seed_first = seed_first;
                spec.penalty_auto = pen.fallback;
                spec.penalty0 = pen.open;
                // A rescue shares this run's work account and global
                // deadline, including replacement model construction.
                spec.rescue = !user_penalty && !scale_aware;
                spec.time_cap = L.time_cap;
                spec.wall_anchor = L.wall_anchor;
                spec.wall_left = L.wall_left;
                // Under work budgets a lane has no wall cap of its own,
                // whether it runs beside the chain at -j >= 2 or as the
                // opt-in sequential lane at -j 1: only the global deadline
                // can truncate it.  Wall mode keeps the historical relative
                // wall guard.
                const Real lane_cap = det_effort()
                  ? std::numeric_limits<Real>::infinity()
                  : std::max(Real(1), kLaneWallFactor * L.time_cap);
                spec.run_wall_cap = lane_cap;
                const Real wall_left_now = L.wall_left
                  - std::chrono::duration<Real>(
                      std::chrono::steady_clock::now()
                      - L.wall_anchor).count();
                spec.wall_cap = std::max(Real(0),
                  std::min(det_effort() ? wall_left_now
                                        : L.time_cap,
                           lane_cap - since_t0()));
                spec.effort_left = L.effort_left;
                spec.threads = IntValue(1);
                spec.build = L.build;
                spec.stop = L.stop;
                spec.clamp_every = true;
                spec.point_cap =
                  L.grant.account == HeuristicLedger::Account::kN
                    ? L.grant.p_left : Real(-1);
                // "[padm-dual-first]" -> "padm-dual-first-dbg"
                const std::string tag(L.tag);
                spec.dbg = tag.substr(1, tag.size() - 2) + "-dbg";
                if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
                  std::cerr << "[" << spec.dbg << "] mip_1st="
                            << (problem->first_block_is_mip() ? 1 : 0)
                            << " budget=" << L.time_cap
                            << "s wall_cap=" << spec.run_wall_cap << "s\n";
                Real lane_best = std::numeric_limits<Real>::infinity();
                PadmRunResult res =
                  padm_run_core(problem, spec, lane_best, t0);
                cand.effort = res.effort;
                cand.effort_at_point = res.effort_at_point;
                cand.wall_cut = res.wall_cut;
                cand.stop = res.stop;
                if (res.found)
                  {
                    cand.found = true;
                    cand.obj   = res.obj;
                    cand.xy    = std::move(res.xy);
                    cand.duals = std::move(res.duals);
                  }
              }
          }
        catch (...)
          {
            cand.found = false;
            cand.obj = Real(1e300);
            cand.xy.clear();
            cand.duals.clear();
          }
        // the instance is gone by here: its teardown is lane time too
        cand.secs = since_t0();
        return cand;
      }

      void
      PadmDriver::padm_run_node(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        // With the built-in ROOT heuristics or root PADM off no root PADM run
        // built the persistent instance; node PADM is not a root heuristic,
        // so it builds the instance at its first run instead (prepare below).
        const bool lazy_build =
          (!latches_.builtin_root_ || !options_.padm_root.root)
          && !padm_.problem
          && !padm_.padm_lazy_failed_;
        node_heur_scaffold(
          options_.padm_root.node_freq > 0
            && (bool(padm_.problem) || lazy_build), data_out,
          "[padm-node]", padm_.padm_node_,
          [&] {
            // no dedup: PADM re-seeds from every point
            if (!padm_.problem)
              {
                // latched: a build that fails is not retried every fire
                try { ensure_padm_problem(); }
                catch (const std::exception&) {}
                if (!padm_.problem)
                  {
                    padm_.padm_lazy_failed_ = true;
                    return false;
                  }
                // the opening penalty padm_run_root would have left behind
                padm_.padm_penalty0_ = padm_penalty(true).open;
              }
            return bool(padm_.problem);
          },
          [&](const HeuristicLedger::Grant& grant, Real& injected_obj) -> int {
            RealVector node_primals(v_.data.num_primal_vars);
            for (Index v = 0; v < v_.data.num_primal_vars; ++v)
              node_primals[v] = data_out->mip_solution[v];

            // pin the objective cut to the incumbent: any point PADM finds
            // below it is an improvement by construction
            const Real ub = data_out->mip_primal_bound;
            const bool have_ub = std::fabs(ub) < Real(1e30);
            if (have_ub)
              padm_.problem->add_or_update_objective_cut(
                ub - Real(1e-4) * std::max(Real(1), std::fabs(ub)));

            // BEERS_PADM_NODE_TRACE: per-run start-point census and outcome
            // (complementarity of the published node point, PADM result).
            static const bool trace_on =
              ::beers::util::beers_env_on("BEERS_PADM_NODE_TRACE", false);
            double tr_obj = 0, tr_maxprod = 0, tr_lmass = 0;
            long tr_both = 0, tr_lnz = 0, tr_snz = 0;
            if (trace_on)
              {
                const auto& lp = v_.model.getLp();
                for (Index v = 0; v < Index(lp.num_col_) &&
                       v < Index(data_out->mip_solution.size()); ++v)
                  tr_obj += lp.col_cost_[v] * data_out->mip_solution[v];
                for (size_t k = 0; k < v_.compl_pairs.size(); ++k)
                  {
                    const auto& p = v_.compl_pairs[k];
                    const double x = data_out->mip_solution[p.first];
                    const double s = v_.compl_at_upper[k]
                      ? double(v_.compl_bound_val[k]) - x
                      : x - double(v_.compl_bound_val[k]);
                    const double l = std::fabs(data_out->mip_solution[p.second]);
                    tr_lmass += l;
                    if (l > 1e-6) ++tr_lnz;
                    if (std::fabs(s) > 1e-6) ++tr_snz;
                    if (l > 1e-6 && std::fabs(s) > 1e-6) ++tr_both;
                    tr_maxprod = std::max(tr_maxprod, std::fabs(s) * l);
                  }
              }
            const auto padm_t0 = std::chrono::steady_clock::now();
            const bool had_point = facts_.point_in_hand(ub);
            // Cap: the wall-clock budget this run would have got.  The time
            // limit is frequently the binding stop, so deterministic mode
            // must REPLACE it with an equivalent budget (same seconds
            // converted to synthetic ticks) rather than drop it.
            // (measurement: docs/determinism.md)
            // The ledger's grant (node_heur_scaffold): the account left,
            // clamped like every engine to the effort and wall left.
            const Real padm_budget_secs =
              budget_.heur_budget(grant.cap, options_.limits.padm_floor, data_out);
            // Deterministic mode has no relative wall cap: the global
            // deadline is the only wall stop, so the work budget must bind
            // inside a block solve too.  Judged only between solves, one
            // block solve ran to the deadline (neos-1337307_0_100: 288 s of
            // node heuristics in 2 runs).  The clamp is the remaining
            // budget itself (factor 1) for every block type, with or without
            // an incumbent (#461; docs/determinism.md, "Node-PADM work
            // budget").
            const double padm_budget_ticks = det_effort()
              ? double(padm_budget_secs) * det_ticks_per_sec() : 0.0;
            const double padm_clamp_factor = 1.0;

            // The run: a fresh solver on the persistent instance, warm
            // started from the node point, at the node opening penalty,
            // with a tight iteration cap and no stall rescue, progress
            // probe, mode switches or debug line of the core.
            PadmRunSpec spec;
            spec.seed = &node_primals;
            spec.seed_first = true;
            spec.penalty0 = padm_.padm_penalty0_;
            spec.rescue = false;
            spec.time_cap = padm_budget_secs;
            spec.wall_cap = det_effort()
              ? std::max(Real(0), budget_.wall_left(data_out))
              : padm_budget_secs;
            spec.clamp_every = det_effort();
            spec.clamp_factor = Real(padm_clamp_factor);
            spec.max_iteration = IntValue(20);
            spec.mode_switches = false;
            spec.probe = false;
            spec.effort_from_run_ticks = true;
            // A run on the no-point account continues on the point account
            // once it holds a point (padm_run_core's point limit).
            spec.point_cap = grant.account == HeuristicLedger::Account::kN
              ? grant.p_left : Real(-1);
            spec.dbg.clear();
            // no external incumbent: +inf is the solver's own default
            Real node_best = std::numeric_limits<Real>::infinity();
            PadmRunResult res =
              padm_run_core(padm_.problem, spec, node_best, padm_t0);

            // Charge the ledger the work this run actually did, converted
            // to the seconds the ledger is denominated in.  ticks_used() is
            // measured, proportional to real cost, and reproducible.
            // (flat-nominal-charge dead end: docs/determinism.md)
            // A throwing run is charged too: returning without charging
            // would let a persistently-throwing node PADM burn wall time at
            // every cadence fire while never draining the ledger meant to
            // stop it.  Capped at this run's budget: a throw before
            // resume() leaves ticks_used() covering the PERSISTENT
            // problem's whole tick history, and the cap keeps the charge
            // to this run's cost.
            const Real padm_secs = res.gave_up
              ? std::max(Real(0), std::min(res.effort, padm_budget_secs))
              : res.effort;
            const Real padm_n = charge_ledger(
              grant, padm_secs, res.gave_up ? Real(-1) : res.effort_at_point);
            padm_.padm_node_.secs += padm_secs;
            ++padm_.padm_node_.runs;
            if (res.gave_up)
              {
                results_.tally_run(
                  "padm-node", padm_secs,
                  std::chrono::duration<Real>(
                    std::chrono::steady_clock::now() - padm_t0).count(),
                  false, MipHeuristicTally::kOwn, had_point,
                  MipHeuristicTally::kLedger, padm_n);
                return -1;  // aborted: no cadence bookkeeping
              }

            if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
              beers::util::log_out() << "[padm-node-dbg] run=" << padm_.padm_node_.runs
                        << " incumbent=" << (have_ub ? 1 : 0)
                        << " clamp=" << (det_effort() ? padm_clamp_factor : 0.0)
                        << "x clamp_hits="
                        << res.clamp_hits
                        << " budget_ticks=" << padm_budget_ticks
                        << " ticks_used=" << res.ticks_used
                        << " iters=" << res.iterations
                        << " limit="
                        << PadmSolver::stop_limit_name(res.limit)
                        << " charged=" << padm_secs << "s wall="
                        << std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - padm_t0).count()
                        << "s confirmations_skipped="
                        << res.confirmations_skipped << "\n";

            if (trace_on)
              std::fprintf(stderr,
                "[padm-node-trace] run=%lld nodes=%lld depth=%lld ub=%.10g "
                "ptobj=%.10g pairs=%zu both=%ld lnz=%ld snz=%ld lmass=%.6g "
                "maxprod=%.3g budget=%.4g penalty0=%.4g | it=%lld status=%d "
                "stop=%s pupd=%lld best=%.10g ticks=%.4g effort=%.4g wall=%.4g\n",
                (long long)padm_.padm_node_.runs,
                (long long)data_out->mip_node_count,
                (long long)data_out->mip_node_depth, double(ub), tr_obj,
                v_.compl_pairs.size(), tr_both, tr_lnz, tr_snz, tr_lmass,
                tr_maxprod, double(padm_budget_secs),
                double(padm_.padm_penalty0_), (long long)res.iterations,
                int(res.status),
                PadmSolver::stop_limit_name(res.limit),
                (long long)res.penalty_updates,
                double(res.best), res.ticks_used,
                double(padm_secs),
                std::chrono::duration<double>(
                  std::chrono::steady_clock::now() - padm_t0).count());
            const bool improved = res.found && (!have_ub || res.obj < ub);
            bool injected = false;
            if (improved)
              injected = injector_.inject_primal_dual(res.xy, res.duals,
                                                     data_in, "[padm-node]");
            injected_obj = res.best;
            // Heuristics report: the ledger charge above is the run's
            // effort.
            results_.tally_run(
              "padm-node", padm_secs,
              std::chrono::duration<Real>(
                std::chrono::steady_clock::now() - padm_t0).count(),
              improved, res.stop, had_point, MipHeuristicTally::kLedger,
              padm_n);
            if (injected)
              results_.tally_accepted("padm-node", injected_obj);
            return injected ? 1 : 0;
          });
      }

      void
      PadmDriver::node_heur_scaffold(bool enabled, const HighsCallbackOutput* data_out,
                         const char* tag, NodeCadence& cadence,
                         const std::function<bool()>& prepare,
                         const std::function<int(const HeuristicLedger::Grant&,
                                                 Real&)>& invoke)
      {
        if (!enabled)
          return;
        if (Dimension(data_out->mip_solution.size())
            != ::beers::util::hgs_num_vars(v_.model))
          return;  // no point published for this dive
        if (!cadence.due())
          return;
        // The ledger's admission (the account left, no per-run cap of its
        // own; a refused call is a skip on the engine's row).
        const HeuristicLedger::Grant grant = budget_.ledger.admit(
          facts_.point_in_hand(data_out->mip_primal_bound), options_.limits.padm_floor,
          std::numeric_limits<Real>::infinity());
        if (std::string(tag) == "[padm-node]")
          census461_admit("node", "padm-node",
                          facts_.point_in_hand(data_out->mip_primal_bound),
                          budget_.ledger, grant);
        if (!grant.admitted)
          {
            const std::string t(tag);
            results_.tally_skip(t.substr(1, t.size() - 2),
                                MipHeuristicTally::kLedger);
            return;
          }
        if (!prepare())
          return;
        // committed to a real run
        latches_.node_heur_ran_this_call_ = true;
        const Real secs_before = cadence.secs;
        Real injected_obj = Real(0);
        const int outcome = invoke(grant, injected_obj);
        if (outcome > 0)
          {
            latches_.node_heur_improved_this_call_ = true;
            cadence.improved();
            if (::beers::util::beers_verbose())
              beers::util::log_out() << tag << " run " << cadence.runs
                        << ": certified candidate " << injected_obj << " ("
                        << (cadence.secs - secs_before) << "s, "
                        << cadence.secs << "s in all)\n";
          }
        else if (outcome == 0)
          cadence.dry();  // self-throttle on repeated dry runs
        // outcome < 0: engine aborted; the ledger already charged by
        // invoke, no cadence bookkeeping.
      }

  } // namespace core
} // namespace beers
