// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicFacts: what every KKT heuristic engine knows about the
///         solve beside its own state -- the effective KKT bounds the MIP
///         core published, the leader/follower twin classes of the KKT
///         model -- and RoundPoints, the points and the dual bound of the
///         call a heuristic run belongs to, with the point-in-hand and
///         root-bound tests on them.  One member of HeuristicManager
///         (`facts`); the drivers get it by reference.  Each value has one
///         writer, named at the value.
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_FACTS_H
#define BEERS_HEURISTIC_FACTS_H 1

#include <vector>

#include "beers/lp_data/Highs.h"

#include <beers/core/candidate_injector.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/kkt_model.h>

namespace beers { namespace core {
  // The round a heuristic run belongs to: the hook call it runs in.  Its
  // points -- the tree's incumbent the call publishes (`primal_bound`; no
  // incumbent: |value| >= 1e30) and, in a root heuristic pass, the round's
  // candidates (`cands`; null outside a pass) -- and the dual bound the call
  // publishes (`dual_bound`; no bound: |value| >= 1e30).  Every caller builds
  // it with of() from its own call: the root heuristic pass over its
  // candidate vector, which it hands to every driver it calls; a separation
  // round, the end-of-root no-point fallback and a node call without
  // candidates.  The point-in-hand test of the heuristics ledger and report
  // and the root-bound stop read it, so every run measures against the
  // bound of its own call.
  struct RoundPoints
  {
      double primal_bound = 1e300;
      double dual_bound = 1e300;
      const std::vector<HeurCandidate>* cands = nullptr;

      // The round of the hook call that published `d`.
      static RoundPoints of(const HighsCallbackOutput& d,
                            const std::vector<HeurCandidate>* cands = nullptr);

      // A point the round may decide on: every built-in candidate that was
      // produced, a user candidate only once the gate accepted it.
      static bool in_hand(const HeurCandidate& c);
      // The smallest objective in hand: the incumbent and every candidate
      // in hand -- user candidates only when `with_user` (they never seed
      // a built-in engine).  1e300 when there is none.
      double best_obj(bool with_user = true) const;
      // Whether a run that starts now has a point in hand (the heuristics
      // ledger's account and the report's column): best_obj() within
      // kHeuristicPointGap of the dual bound (no bound: any point;
      // heuristicPointInHand).
      bool point_in_hand() const;
      // True when an incumbent of objective `obj` is optimal within the
      // tree's tolerances `gap` against the dual bound (heuristicGapClosed;
      // false without a usable bound or point): every heuristic skips /
      // stops there (the heur_proves_optimal idiom).
      bool at_bound(double obj, const MipGapTolerances& gap) const;
  };

  struct HeuristicFacts
  {
      using Real       = double;
      using Index      = int;
      using Count      = int;
      using Dimension  = int;
      using RealVector = std::vector<Real>;

      // EFFECTIVE KKT bounds: model_'s column bounds intersected with the
      // presolved boxes the MIP core publishes through the hook
      // (HighsCallbackOutput::effective_col_lower/upper), adopted once, at
      // the first call that carries them (KktHeuristics::adopt_effective_bounds,
      // their writer).  Empty until then; every reader falls back to model_.
      RealVector eff_lb_, eff_ub_;
      // The tree's optimality tolerances of the current hook call
      // (MipHeuristicHook::noteGapTolerances; writer: the hook adapter,
      // before every call).  Read by every closed-gap stop.
      MipGapTolerances gap;
      // Leader/follower twin classes of the KKT model, found once by
      // leader_lift (their writer): per class the leader and the follower
      // columns of one identical KKT column.  Empty on a model without
      // twins.
      bool leader_twins_found_ = false;
      std::vector<std::vector<int>> twin_leaders_, twin_followers_;

      // Effective bound of KKT column `col` (the model's when none adopted).
      Real eff_lb(const Highs& model, Index col) const;
      Real eff_ub(const Highs& model, Index col) const;

      // The leader-lifted root point (docs/heuristics.md, "Leader-lifted
      // second seed").  Twins are a leader and a follower primal column with
      // the same column in the KKT model (same rows, same coefficients),
      // the same leader cost and integrality, and follower cost 0 on the
      // follower column.  The lift moves each follower twin's value onto
      // its leader twins, within the effective boxes; every KKT row and the
      // objective keep their values.  Returns false, leaving `lifted`
      // untouched, when nothing moves by more than the feasibility
      // tolerance (always on a model without twins).
      bool leader_lift(const KktView& v, const HeuristicOptions& options,
                       const RealVector& point, RealVector& lifted);
      // The twin classes of leader_lift, among the cost-free follower
      // columns `free_followers` (non-empty) and the leader columns.
      void detect_twins(const KktView& v,
                        const std::vector<Index>& free_followers);
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_FACTS_H
