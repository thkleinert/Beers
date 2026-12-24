// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  UserHeuristicHost: the host of the user-defined heuristics
///         (bilevel_heuristic.h) -- their calls at the root slots, the
///         separation rounds and the nodes, each on its own budget, and the
///         services a context offers (follower_response, submit_primal's
///         dual completion; user_heuristic_services.cpp).  The context and
///         sink of a call are in user_heuristic_call.h.
///
///         Everything here runs only when the caller registered a heuristic
///         (UserHeuristicState::heuristics non-empty); every dispatch site
///         is guarded on that, which is what keeps a solve without
///         registrations byte-identical.  It holds the user heuristics'
///         state (UserHeuristicState) and, of the driver context
///         (heuristic_driver_context.h), the budget, results, options,
///         facts and candidate injector.
// -----------------------------------------------------------------------------

#ifndef BEERS_USER_HEURISTIC_HOST_H
#define BEERS_USER_HEURISTIC_HOST_H 1

#include <functional>
#include <limits>
#include <vector>

#include "beers/lp_data/Highs.h"

#include <beers/core/bilevel_heuristic.h>
#include <beers/core/candidate_injector.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_driver_context.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_model.h>

namespace beers
{
  namespace core
  {
    class UserHeuristicHost
    {
    public:
      using Real            = KktModel::Real;
      using Dimension       = KktModel::Dimension;
      using Count           = KktModel::Count;
      using Index           = KktModel::Index;
      using RealVector      = KktModel::RealVector;
      using InstanceData    = KktModel::InstanceData;
      using GreedyHeuristic = greedy::BilevelGreedy;

      UserHeuristicHost(const KktView& v, UserHeuristicState& user,
                        const HeuristicDriverContext& ctx)
        : v_(v), user_(user), budget_(ctx.budget), results_(ctx.results),
          options_(ctx.options), facts_(ctx.facts), injector_(ctx.injector)
      {}

      using UserHeuristic = UserHeuristicState::UserHeuristic;
      // BEERS_DETERMINISTIC charge per certification beyond its repair LP:
      // this fixed term + (nnz + cols + rows) of the KKT model.
      static constexpr double kUserCertFixedTicks = 5.0e3;
      struct UserRunResult
      {
        bool ran = false;
        bool found = false;          // a candidate was submitted (any verdict)
        Real best_obj = Real(1e300); // best submitted objective
        Real secs = Real(0);         // wall seconds of the call
        Real effort = Real(0);       // LP work seconds plus admission
        int  accepted = 0;           // node: points the gate took (armed)
        Real accepted_obj = Real(1e300);  // node: the last (best) of them
        bool threw = false;
      };
      // on_solve_start for every entry, once per solve (first hook call).
      void
      user_solve_start(const HighsCallbackOutput* data_out);
      // ONE call of ONE user heuristic: the user ledger's admission
      // (HeuristicBudget::user_ledger: its account left, the schedule's
      // time_cap as the per-call cap when set, clamped to the -t deadline;
      // a refused call does not run), a context and a sink valid for the
      // call, the ledger's charge when it ends, exception isolation
      // (disabled after kUserMaxThrows consecutive throws).
      // `buffer` != nullptr: ROOT mode -- submissions are queued into it as
      // kUser candidates and CERTIFIED when the call ends (verdict in
      // c.cert; only accepted ones count in the round's decisions), then
      // compete in the round's inject_best; the call leaves a
      // heuristics-table row with its best accepted point.  nullptr: NODE mode -- every submission is
      // certified at once through data_in.  Never touches the built-in
      // engines' ledger.  `round`: the points of the call's round, for the
      // user ledger's admission.
      UserRunResult
      run_user_heuristic(UserHeuristic& u, HeuristicCallPoint call_point,
                         const HighsCallbackOutput* data_out,
                         HighsCallbackInput* data_in,
                         std::vector<HeurCandidate>* buffer,
                         const RoundPoints& round);
      // kNode: every kNode entry on the user ledger -- own warm-up
      // (node_start), node_freq / node_min_depth and backoff.  Never the
      // built-in ledger, never the dry streak, not switched off by
      // node_heur_off_.
      void
      user_run_node(const HighsCallbackOutput* data_out,
                    HighsCallbackInput* data_in);
      // kRootSepaRound: the opt-in entries, after the completion lane,
      // appending to the SAME candidate vector (one inject_best per round);
      // each on a cumulative sepa-round pool of one call cap.  True when
      // one ran.
      bool
      sepa_round_user(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in,
                      std::vector<HeurCandidate>& cands);
      // A root slot of the root heuristic pass (root_heuristic_pass.h):
      // every registered entry of `slot` whose schedule has a bit of
      // `user_bits`, in registration order, each on the user ledger (the
      // pass's own deadline latch is deliberately not consulted); skipped
      // only once `stopped_at_bound` is set or the -t wall deadline has
      // passed.  `user_cp` is the call point the contexts report, except
      // in the defensive late first pass (`user_bits` holds kRoot and
      // kRootDone), where each entry reports the one it registered for
      // (kRoot when it has both).  The candidates join `cands`; `round` is
      // the pass's points over them (each call's admission); after an
      // entry added one, `stopped_at_bound` latches on the pass's
      // `proves_optimal` (a user point at the root bound ends the round
      // like any other).  True when at least one ran.
      bool
      root_slot_user(RootSlot slot, unsigned user_bits,
                     HeuristicCallPoint user_cp,
                     const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in,
                     std::vector<HeurCandidate>& cands,
                     const RoundPoints& round,
                     bool& stopped_at_bound,
                     const std::function<bool()>& proves_optimal);
      // One call's own cap: time_cap, or none (+inf: the user ledger
      // decides) when 0.
      Real
      user_call_cap(const UserHeuristic& u) const;

      // The context's follower_response service: the follower's response
      // at leader `x` through a private BilevelGreedy (HPR fallback off),
      // within `wall_cap` wall seconds -- or, with `tick_mode`
      // (BEERS_DETERMINISTIC), within `wall_cap` EFFORT seconds enforced in
      // simplex ticks (the wall then only a safety net); `effort_used`
      // receives the effort spent.
      FollowerResponse
      user_follower_response(const RealVector& x,
                             const HighsCallbackOutput* data_out,
                             Real wall_cap, bool tick_mode = false,
                             Real* effort_used = nullptr);
      // submit_primal's dual completion: a KKT completion of the primal
      // point `xy` = [x | y] -- the KKT LP with the primal block FIXED at xy
      // and every dual whose primal side is slack pinned to 0, solved for
      // the dual block (and any auxiliary column, e.g. SD-exact's) --
      // written to `full`.  False when there is none (y is not a follower
      // optimum at x, or the point violates a row or bound), or when the
      // budget runs out: `budget` seconds of wall, or with `tick_mode`
      // (BEERS_DETERMINISTIC) effort seconds enforced in simplex ticks;
      // `effort_used` receives the effort spent.  Independent of the
      // certifier's pair-based dual repair, which does not run when the
      // model carries no complementarity pairs.
      // `wall_limit` is the -t deadline's remaining wall time: the
      // completion never starts at or past it, and its wall stop (also the
      // tick mode's safety net) is clamped to it.
      bool
      user_complete_duals(const RealVector& xy, RealVector& full, Real budget,
                          bool tick_mode, Real* effort_used,
                          Real wall_limit);
      // The model's infinite_bound: a submitted value at or beyond it cannot
      // be a primal value (the solver object reads it as an infinite bound).
      double
      user_value_limit() const;
      // The non-simplex part of one certification, in ticks (det mode).
      double
      user_cert_floor() const;
      // The KKT model's objective (linear part + offset) at a full vector.
      Real
      kkt_objective(const RealVector& full) const;
      Index
      num_kkt_cols() const;

    private:
      const KktView v_;
      UserHeuristicState& user_;
      HeuristicBudget& budget_;
      HeuristicResults& results_;
      const HeuristicOptions& options_;
      const HeuristicFacts& facts_;
      CandidateInjector& injector_;
    }; // class UserHeuristicHost
  } // namespace core
} // namespace beers

#endif // BEERS_USER_HEURISTIC_HOST_H
