// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line body of HeuristicManager::configure_root_engines (see
///         heuristic_manager.h).  The budget, the engine state and the
///         results table have their own files.
// -----------------------------------------------------------------------------

#include <set>

#include <beers/core/heuristic_manager.h>

#include <algorithm>
#include <cmath>

#include <beers/util/log_layout.hpp>

namespace beers::core
{
// Decide which root engines run, and under what gates, from the instance's
// own shape (the leader/follower coupling fraction) and the PADM options.
// Lives here rather than on the reformulation because every value it writes
// is this object's state; the reformulation only supplies the instance.
void
HeuristicManager::configure_root_engines(const InstanceData& data,
                                         const PadmRootOptions& opts,
                                         const util::FeatureControlFields& features)
      {
        // Greedy follower-response heuristic, peer of PADM, at every thread
        // count.  It runs FIRST, ahead of PADM: it targets large
        // pure-continuous LP-LP models where PADM does not complete a single
        // ADM alternation inside its cap (measured iters=0 on 28 of 31 such
        // instances, unchanged at 4x the cap) while greedy needs one
        // follower LP, and its point opens PADM warm-started with its
        // objective already cut off.
        //
        // Running it CONCURRENTLY with PADM measured worse: PADM then
        // starts with no point in hand, draws the no-point budget and opens
        // without the greedy seed's objective cut.
        // bilevel_greedy=off opts out.
        latches.greedy_enabled_ = features.bilevel_greedy;

        // ---- Coupling gate -------------------------------------------------
        // Greedy completes a fixed leader to the follower's response.  What
        // decides whether that completion can be UL feasible is not the
        // NUMBER of upper-level rows but how many of them contain LOWER-level
        // variables: a leader-only UL row is decided before the follower
        // responds and the bound-move sweep can steer it, while a coupling
        // row is only determined by the response, so the completion cannot
        // aim at it.  B is exactly the UL-rows x LL-vars block.
        //
        // Measured over 46 instances spanning 0..21340 UL rows, hits vs the
        // coupling fraction:
        //     frac == 0        25 hits / 28
        //     frac <= 0.091     2 hits / 2   (mushroom-best_50_50 0.046 ->
        //                                     Time limit -> Optimal;
        //                                     exp-1-500-5-5_50_50 0.091)
        //     frac >= 0.148     0 hits / 16
        // so the threshold sits in the gap between 0.091 and 0.148.  This is
        // NOT a count gate: mushroom-best_50_50 has 4290 UL rows and passes,
        // general30-20-10-20-20-10 has 20 and does not.  The whole
        // interdiction/OR family is coupling-free (the budget row is
        // leader-only), so greedy's design case is kept.
        //
        // SCOPE: ONE gate off this fraction.
        // coupling_max (0.10) disables greedy-root ENTIRELY above
        // the threshold, and the chain has exactly one order: completion,
        // then PADM.
        //
        // Why the completion is gated.  A high coupling fraction is
        // exactly the signal that an ARBITRARY follower completion cannot
        // satisfy the upper-level rows, so greedy's point is likely WEAK
        // there.  A weak point is not merely useless, it is expensive: it
        // takes the chain's opening slot, it draws down the ledger's point
        // account, and it moves PADM from the no-point account (the whole
        // N) to the point account (what P has left).
        //
        // MEASURED, 19 instances, both signs present:
        //   neos-933966_50_50 (coupling 0.2594, minimisation) greedy-first
        //     shipped 484405 against PADM's 12320 -- a 39x loss, mechanism
        //     confirmed: greedy's point collapsed padm-alt from 25.45 s
        //     (finding 12320) to 3.37 s (finding nothing).
        //   neos-934278_50_50 (coupling 0.2986) PADM finds nothing either
        //     way and greedy's 468435 is still accepted -- the first primal
        //     ever produced on that instance.
        // Gating the completion recovers the first and gives the second
        // away; the gate below prices that loss.
        //
        // Running the completion AFTER PADM instead does not recover
        // 933966: greedy's PRIMARY pass still produces its point before
        // padm-alt is reached, so have_point() is already true there and
        // padm-alt's cap still collapses to 0.  The QUALITY gate
        // (have_point, root_heuristic_pass.cpp), which stops a 99.93%-gap
        // point from counting as a point, is what returns that budget.
        //
        // CAVEAT to revisit: in that sample every coupling-heavy model is a
        // _50_50 split, so predicate and split are confounded.
        {
          std::set<Index> coupling_rows;
          for (Count p = 0; p < data.B.num_nonzeros(); ++p)
            if (data.B.row(p) < Index(data.ul_num_primal_constraints))
              coupling_rows.insert(data.B.row(p));
          const Index ul_rows = Index(data.ul_num_primal_constraints);
          const Index ll_rows = Index(data.ll_num_primal_constraints);
          const Index total_rows = ul_rows + ll_rows;
          greedy.coupling_frac_ = total_rows > 0
            ? Real(coupling_rows.size()) / Real(total_rows) : Real(0);
          if (::beers::util::beers_env_on("BEERS_COUPLING_DIAG", false))
            beers::util::log_out() << "[coupling] ul_rows=" << ul_rows
                      << " ul_rows_with_ll_vars=" << coupling_rows.size()
                      << " ll_rows=" << ll_rows
                      << " total=" << total_rows
                      << " coupling_frac=" << greedy.coupling_frac_ << "\n";
          // The threshold: 0.10, where the hit table of a bound-move sweep
          // put it (the sweep measured worthless on the full curated set: 33
          // fires and 248.9 s, 95% of it on fires that improved nothing).
          constexpr Real coupling_max = Real(0.10);
          // `coupling_gated` decides whether greedy runs AT ALL (see the
          // completion gate below).
          const bool coupling_gated = greedy.coupling_frac_ > coupling_max;
          // The gate stops the COMPLETION.  The 434 attribution sweep priced
          // the completion above the threshold, across 103 instances:
          //
          //     engine        tot_s   found   SURVIVED   surv&opt
          //     greedy-root  1007.2      81          1          0
          //     padm-root     284.6      87         75         35
          //     padm-alt       42.0      61         11          5
          //
          // greedy-root is the most expensive engine in the chain there and
          // its point survives ONCE, with no proven optimum -- PADM has
          // already produced something better by the time it runs.  1007.2 s
          // of the 1271.2 s greedy-root spends over the whole curated set is
          // in this bucket, concentrated in four instances that each burn
          // 170-254 s and find NOTHING (cuanza_50_50, jarama_50_50, ex9, ex10)
          // and in sing44/sing326 at 78.4 s and 66.8 s, likewise nothing.
          //
          // The one survival is `neos-934278_50_50` (coupling 0.2986).  At
          // -t 300: with greedy it reports 468435 against a dual of 259.5 --
          // a 99.94% gap on a TIME LIMIT solve -- and the incumbent then arms
          // a 15.1 s complementarity probe that moves the bound by zero.
          // With bilevel_greedy=off, PADM gets the freed budget, runs four passes,
          // and finds nothing: primal inf, SAME dual 259.5, 138 vs 136 nodes.
          // So what the gate costs is one worthless-but-feasible point on an
          // instance that times out either way.
          const bool completion_gated =
            coupling_gated && latches.greedy_enabled_;
          if (completion_gated)
            {
              if (opts.root && ::beers::util::beers_verbose())
                beers::util::log_out() << "[greedy-root] disabled: " << greedy.coupling_frac_
                          << " of all rows are upper-level rows containing "
                             "lower-level variables (> " << coupling_max
                          << ")\n";
              latches.greedy_enabled_ = false;
            }
        }

        // LP-point rounding (side-fix + polish), the cheapest peer: one
        // warm LP per root point.  bilevel_rounding=off opts out.
        latches.rounding_enabled_ = features.bilevel_rounding;
        // Rounding is an IMPROVER only (round-cand): it re-optimises the
        // leader objective over each found candidate's own complementarity
        // pattern (45.4 s over the 434 attribution sweep; see the polish
        // asymmetry at its call site).  Rounding the relaxation point as a
        // PRODUCER measured worthless in that sweep: 326 runs, 324.3 s, 239
        // found nothing, 48 a point WORSE than what was in hand, best point
        // exactly TWICE, and neither changed an outcome.  The rounding
        // polish does not fire at nodes.
      }

} // namespace beers::core
