// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  UserHeuristicHost scheduling (see user_heuristic_host.h and
///         bilevel_heuristic.h): on_solve_start, run_user_heuristic with
///         the certification of the root's queued points, and the
///         separation-round and node schedules.  The call's context and
///         sink are in user_heuristic_call.h, the services in
///         user_heuristic_services.cpp.
// -----------------------------------------------------------------------------


#include <beers/core/user_heuristic_host.h>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <exception>
#include <functional>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include <beers/util/env_flag.hpp>
#include <beers/core/user_heuristic_call.h>
#include "beers/util/det_effort.hpp"

namespace beers
{
  namespace core
  {
      using user_heuristic::UserHeurContext;
      using user_heuristic::UserHeurSink;

      void
      UserHeuristicHost::user_solve_start(const HighsCallbackOutput* data_out)
      {
        user_.user_solve_started_ = true;
        for (UserHeuristic& u : user_.heuristics)
          {
            if (u.disabled)
              continue;
            UserHeurContext ctx;
            ctx.data = &v_.data;
            ctx.model = &v_.model;
            ctx.n_kkt = num_kkt_cols();
            ctx.first_dual = v_.first_dual_var_idx;
            ctx.col_pairs = &v_.compl_pairs;
            ctx.row_pairs_v = &v_.compl_row_pairs;
            if (!facts_.eff_lb_.empty())
              {
                ctx.eff_lb = &facts_.eff_lb_;
                ctx.eff_ub = &facts_.eff_ub_;
              }
            ctx.d = data_out;
            ctx.cp = HeuristicCallPoint::kRoot;
            ctx.t0 = std::chrono::steady_clock::now();
            ctx.det = util::det_effort();
            try
              {
                u.h->on_solve_start(ctx);
              }
            catch (const std::exception& e)
              {
                std::cerr << "[user-heur] " << u.name
                          << ": on_solve_start threw: " << e.what() << "\n";
                if (++u.throws_in_row >= UserHeuristicState::kUserMaxThrows)
                  u.disabled = true;
              }
            catch (...)
              {
                std::cerr << "[user-heur] " << u.name
                          << ": on_solve_start threw an unknown exception\n";
                if (++u.throws_in_row >= UserHeuristicState::kUserMaxThrows)
                  u.disabled = true;
              }
          }
      }

      UserHeuristicHost::Real
      UserHeuristicHost::user_call_cap(const UserHeuristic& u) const
      {
        return u.sched.time_cap > 0.0
          ? Real(u.sched.time_cap)
          : std::numeric_limits<Real>::infinity();
      }

      UserHeuristicHost::UserRunResult
      UserHeuristicHost::run_user_heuristic(UserHeuristic& u,
                                            HeuristicCallPoint call_point,
                                            const HighsCallbackOutput* data_out,
                                            HighsCallbackInput* data_in,
                                            std::vector<HeurCandidate>* buffer,
                                            const RoundPoints& round)
      {
        UserRunResult res;
        // The user ledger's admission (the same rule as the built-in
        // engines' ledger, its own accounts): the schedule's time_cap is the
        // per-call cap when set, the account left otherwise.
        const std::string row =
          call_point == HeuristicCallPoint::kNode ? u.name + " (nodes)"
          : call_point == HeuristicCallPoint::kRootSepaRound
            ? u.name + " (sepa)" : u.name;
        const bool had_point = round.point_in_hand();
        const HeuristicLedger::Grant grant = budget_.user_ledger.admit(
          had_point, options_.limits.user_floor, user_call_cap(u));
        if (!grant.admitted)
          {
            results_.tally_skip(row, MipHeuristicTally::kUserLedger);
            return res;
          }
        const Real cap = grant.cap;
        const std::size_t n0 = buffer ? buffer->size() : 0;
        const Real wall = std::max(Real(0), budget_.wall_left(data_out));

        UserHeurContext ctx;
        ctx.data = &v_.data;
        ctx.model = &v_.model;
        ctx.n_kkt = num_kkt_cols();
        ctx.first_dual = v_.first_dual_var_idx;
        ctx.col_pairs = &v_.compl_pairs;
        ctx.row_pairs_v = &v_.compl_row_pairs;
        if (!facts_.eff_lb_.empty())
          {
            ctx.eff_lb = &facts_.eff_lb_;
            ctx.eff_ub = &facts_.eff_ub_;
          }
        ctx.d = data_out;
        ctx.cp = call_point;
        ctx.depth = call_point == HeuristicCallPoint::kNode && data_out
          ? int(data_out->mip_node_depth) : 0;
        ctx.cap = double(std::max(Real(0), cap));
        ctx.wall_left = double(wall);
        ctx.det = util::det_effort();
        // The remaining per-heuristic pool is already in the active
        // denomination; do not renew it or clamp work by measured wall time.
        ctx.effort = data_out
          ? double(std::max(Real(0),
                            std::min(cap, budget_.bnb_time_left(data_out))))
          : double(cap);
        ctx.fr = [this, data_out](const std::vector<double>& x, double left,
                                  bool tick_mode, double* used) {
          Real u = Real(0);
          FollowerResponse r =
            user_follower_response(x, data_out, Real(left), tick_mode, &u);
          if (used) *used = double(u);
          return r;
        };
        ctx.effort_left = ctx.det ? ctx.effort : ctx.cap;
        ctx.t0 = std::chrono::steady_clock::now();
        UserHeurSink sink(*this, injector_, u, ctx, data_in, buffer);

        HeuristicResults::HeurRunning live_mark(results_, u.name);
        res.ran = true;
        try
          {
            u.h->run(ctx, sink);
            u.throws_in_row = 0;
          }
        catch (const std::exception& e)
          {
            res.threw = true;
            std::cerr << "[user-heur] " << u.name << " threw: " << e.what();
          }
        catch (...)
          {
            res.threw = true;
            std::cerr << "[user-heur] " << u.name
                      << " threw an unknown exception";
          }
        if (res.threw)
          {
            // Per heuristic, never per call point: the rest of the
            // portfolio carries on.  Points it submitted before throwing
            // stay in (the gate judges them like any other).
            if (++u.throws_in_row >= UserHeuristicState::kUserMaxThrows)
              {
                u.disabled = true;
                std::cerr << " -- " << u.throws_in_row
                          << " consecutive throws: disabled for the rest of "
                             "the solve\n";
              }
            else
              std::cerr << " -- search continues without it\n";
          }
        res.found = sink.found();
        res.best_obj = Real(sink.best_obj());
        res.accepted = sink.accepted();
        res.accepted_obj = Real(sink.accepted_obj());
        if (buffer)
          {
            // ROOT mode: certify the call's queued points NOW, so the
            // round's decisions (have_point, the at-bound stop, the
            // pass-found flag) see only points the gate ACCEPTED -- an
            // uncertified or rejected user point must never starve a
            // built-in engine.  Verdicts are memoised in c.cert.
            //
            // BOUNDED: best objective first, and STOP at the first
            // acceptance -- only the best accepted point matters to those
            // decisions, and it is the point left ARMED (the worse ones
            // stay kUnknown; inject_best sorts best-first, so it re-offers
            // this one before it could ever reach them).  Also stop once
            // the call's own cap or the -t deadline has passed (the best
            // point is always certified, unless the deadline is gone); the
            // points not reached are DROPPED (kRejected) -- one repair LP
            // each is exactly the cost a flood of submissions must not
            // impose.  The time is the heuristic's own (row time, charged
            // to the user ledger), never the built-in engines' ledger.
            std::vector<std::size_t> idx;
            for (std::size_t k = n0; k < buffer->size(); ++k)
              idx.push_back(k);
            std::stable_sort(idx.begin(), idx.end(),
                             [buffer](std::size_t a, std::size_t b)
                             { return (*buffer)[a].obj < (*buffer)[b].obj; });
            // BEERS_DETERMINISTIC: the stop is the certification's own WORK
            // (the repair LP's ticks, HighsCallbackInput::
            // user_solution_cert_ticks) against the call's deterministic
            // account, so which points get certified does not depend on
            // machine load; the -t deadline still stops it.  Otherwise the
            // call's wall cap, as before.
            res.found = false;
            res.best_obj = Real(1e300);
            bool stop = false;
            std::size_t dropped = 0;
            const double cert_floor = user_cert_floor();
            // wall mode: the certification's OWN allowance -- one call cap
            // measured from here, so a heuristic that ran to its cap still
            // gets its points judged (total <= ~2x cap)
            const auto cert_t0 = std::chrono::steady_clock::now();
            for (std::size_t q = 0; q < idx.size(); ++q)
              {
                HeurCandidate& c = (*buffer)[idx[q]];
                if (!stop)
                  stop = budget_.wall_left(data_out) <= Real(0)
                         || q >= std::size_t(
                                  CandidateInjector::kUserMaxCertifications)
                         || (q > 0
                             && (ctx.det
                                   ? ctx.effort_left <= 0.0
                                   : std::chrono::duration<double>(
                                       std::chrono::steady_clock::now()
                                       - cert_t0).count() >= ctx.cap));
                if (stop)
                  {
                    c.cert = HeurCandidate::Cert::kRejected;
                    ++dropped;
                    continue;
                  }
                const double cert0 = data_in->user_solution_cert_ticks;
                const bool accepted = injector_.try_candidate(c, data_in);
                // charged: the repair LP's ticks, plus one tick per KKT
                // nonzero for the work that is not simplex work (the
                // postsolve and the feasibility check, O(nnz) passes; a
                // certification that never reaches a repair LP still
                // costs that).  Calibrated: bmilplib_410_8, 306k nonzeros,
                // ~1.8 ms per repair-free certification = ~1.2 ticks/nnz at
                // the reference rate.  The fixed term covers the per-call
                // overhead that does not scale with the model (measured
                // ~22 us per certification on hp1.dat-100, = ~4.6e3 ticks).
                if (ctx.det)
                  ctx.effort_left -=
                    (data_in->user_solution_cert_ticks - cert0 + cert_floor)
                    / util::det_ticks_per_sec();
                if (accepted)
                  {
                    res.found = true;
                    res.best_obj = c.obj;
                    break;   // the best accepted point; the rest: kUnknown
                  }
              }
            if (dropped && ::beers::util::beers_verbose())
              std::cerr << "[user-heur] " << u.name << ": " << dropped
                        << " queued point(s) dropped uncertified (cap or "
                           "deadline passed)\n";
            ++u.root_runs;
          }
        res.effort = Real(std::max(0.0, ctx.effort - ctx.effort_left));
        // Account for a callback admission even if it invokes no LP service.
        if (ctx.det) res.effort += Real(kUserCertFixedTicks / util::det_ticks_per_sec());
        res.secs = Real(ctx.elapsed());
        if (buffer)
          // the row reports the best ACCEPTED point (certification included
          // in the time)
          results_.record_heur_result(
            {u.name, res.found, res.found ? res.best_obj : Real(0), res.secs});
        // The user ledger's charge, and the heuristics report: one row per
        // heuristic and call point; a call that used up its cap stopped on
        // it.
        {
          const Real charged = util::det_effort() ? res.effort : res.secs;
          budget_.user_ledger.charge(grant, charged);
          results_.tally_run(row, charged,
                             res.secs, res.found || res.accepted > 0,
                             ctx.time_left() <= 0.0
                                ? MipHeuristicTally::kCap
                                : MipHeuristicTally::kOwn,
                              had_point, MipHeuristicTally::kUserLedger,
                              grant.account == HeuristicLedger::Account::kN
                                ? charged : Real(0));
          if (!buffer && res.accepted > 0)
            results_.tally_accepted(row, res.accepted_obj);
        }
        if (::beers::util::beers_verbose() && ctx.time_left() <= 0.0
            && res.secs > ctx.cap + 1.0)
          std::cerr << "[user-heur] " << u.name << " overran its cap ("
                    << res.secs << "s against " << ctx.cap
                    << "s): poll should_stop()\n";
        return res;
      }

      bool
      UserHeuristicHost::root_slot_user(
        RootSlot slot, unsigned user_bits, HeuristicCallPoint user_cp,
        const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
        std::vector<HeurCandidate>& cands, const RoundPoints& round,
        bool& stopped_at_bound,
        const std::function<bool()>& proves_optimal)
      {
        if (user_.heuristics.empty())
          return false;
        bool ran = false;
        for (UserHeuristic& u : user_.heuristics)
          {
            if (u.disabled || (u.sched.call_points & user_bits) == 0
                || u.sched.root_slot != slot)
              continue;
            if (stopped_at_bound || budget_.wall_left(data_out) <= Real(0))
              {
                if (::beers::util::beers_verbose())
                  std::cerr << "[user-heur] " << u.name << " skipped: "
                            << (stopped_at_bound ? "root bound attained"
                                                 : "no wall time left")
                            << "\n";
                continue;
              }
            // The defensive late first pass takes both bits: report the one
            // this entry registered for (kRoot when it has both).
            const HeuristicCallPoint cp =
              (user_bits & unsigned(HeuristicCallPoint::kRoot))
                && (user_bits & unsigned(HeuristicCallPoint::kRootDone))
              ? ((u.sched.call_points & unsigned(HeuristicCallPoint::kRoot))
                   ? HeuristicCallPoint::kRoot
                   : HeuristicCallPoint::kRootDone)
              : user_cp;
            const std::size_t n0 = cands.size();
            const UserRunResult res =
              run_user_heuristic(u, cp, data_out, data_in, &cands, round);
            ran = ran || res.ran;
            // A user point at the root bound ends the round like any other
            // (the stop rules see user candidates; only the SEEDS do not).
            if (cands.size() > n0)
              stopped_at_bound = stopped_at_bound || proves_optimal();
          }
        return ran;
      }

      bool
      UserHeuristicHost::sepa_round_user(const HighsCallbackOutput* data_out,
                                         HighsCallbackInput* data_in,
                                         std::vector<HeurCandidate>& cands)
      {
        if (!user_.has_user(unsigned(HeuristicCallPoint::kRootSepaRound)))
          return false;
        if (Dimension(data_out->mip_solution.size()) != num_kkt_cols())
          return false;   // no point published
        bool ran = false;
        for (UserHeuristic& u : user_.heuristics)
          {
            if (u.disabled
                || (u.sched.call_points
                    & unsigned(HeuristicCallPoint::kRootSepaRound)) == 0)
              continue;
            if (budget_.wall_left(data_out) <= Real(0))
              break;
            // The user ledger admits and charges the call.
            const UserRunResult res =
              run_user_heuristic(u, HeuristicCallPoint::kRootSepaRound,
                                 data_out, data_in, &cands,
                                 RoundPoints::of(*data_out));
            ran = ran || res.ran;
          }
        return ran;
      }

      void
      UserHeuristicHost::user_run_node(const HighsCallbackOutput* data_out,
                                       HighsCallbackInput* data_in)
      {
        // Its OWN scaffold, deliberately not node_heur_scaffold: that one
        // admits on the built-in ledger and feeds the dry streak, and a user
        // heuristic is on the user ledger.  Same shape otherwise: skip
        // cadence with exponential backoff, one log line per improvement.
        if (Dimension(data_out->mip_solution.size()) != num_kkt_cols())
          return;   // no point published
        const Real clock = budget_.heur_clock(data_out);
        for (UserHeuristic& u : user_.heuristics)
          {
            if (u.disabled
                || (u.sched.call_points & unsigned(HeuristicCallPoint::kNode))
                     == 0)
              continue;
            // The schedule's own warm-up, when it sets one (the user
            // ledger's admission is the default gate).
            if (u.sched.node_start > 0.0 && clock < Real(u.sched.node_start))
              continue;
            // shallower nodes neither fire nor count
            if (data_out->mip_node_depth < u.sched.node_min_depth)
              continue;
            const long long freq = std::max(1, u.sched.node_freq);
            if (user_.user_node_pub_freq_ > 0)
              {
                // the user heuristics own the publication cadence: node_freq
                // counts evaluated open nodes
                u.node_nodes += user_.user_node_pub_freq_;
                if (u.node_nodes < freq)
                  continue;
                u.node_nodes = 0;
              }
            else if (++u.node_dispatch % freq != 0)
              continue;   // built-in cadence: node_freq counts dispatches
            if (u.sched.backoff && !u.node.due())
              continue;
            const UserRunResult res = run_user_heuristic(
              u, HeuristicCallPoint::kNode, data_out, data_in, nullptr,
              RoundPoints::of(*data_out));
            if (!res.ran)
              continue;   // the user ledger refused it
            u.node.secs += util::det_effort() ? res.effort : res.secs;
            ++u.node.runs;
            if (res.accepted > 0)
              {
                u.node.improved();
                beers::util::log_out() << u.tag << " run " << u.node.runs
                          << ": improved incumbent to " << res.accepted_obj
                          << " (" << res.secs << "s, " << u.node.secs
                          << "s in all)\n";
              }
            else if (u.sched.backoff)
              u.node.dry();
          }
      }

  } // namespace core
} // namespace beers
