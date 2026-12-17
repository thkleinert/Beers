// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicFacts: what every KKT heuristic engine knows about the
///         solve beside its own state -- the effective KKT bounds the MIP
///         core published, the leader/follower twin classes of the KKT
///         model, the root dual bound of the latest root heuristic round,
///         and the point-in-hand test of a run on the points of its round
///         (RoundPoints).  One member of HeuristicManager (`facts`); the
///         drivers get it by reference.  Each value has one writer, named
///         at the value.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_FACTS_H
#define BEERS_HEURISTIC_FACTS_H 1

#include <vector>

#include "Highs.h"

#include <beers/core/candidate_injector.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/kkt_model.h>

namespace beers { namespace core {
  // The points a heuristic run starts with, for the point-in-hand test of
  // the heuristics ledger and report (HeuristicFacts::point_in_hand): the
  // tree's incumbent as the run's round sees it (`primal_bound`; no
  // incumbent: |value| >= 1e30) and, in a root heuristic pass, the round's
  // candidates (`cands`; null outside a pass).  The pass builds one over
  // its candidate vector and hands it to every driver it calls; a
  // separation round, the end-of-root fallback and a node call pass the
  // tree's incumbent alone.
  struct RoundPoints
  {
      double primal_bound = 1e300;
      const std::vector<HeurCandidate>* cands = nullptr;

      // A point the round may decide on: every built-in candidate that was
      // produced, a user candidate only once the gate accepted it.
      static bool in_hand(const HeurCandidate& c);
      // The smallest objective in hand: the incumbent and every candidate
      // in hand -- user candidates only when `with_user` (they never seed
      // a built-in engine).  1e300 when there is none.
      double best_obj(bool with_user = true) const;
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
      // Leader/follower twin classes of the KKT model, found once by
      // leader_lift (their writer): per class the leader and the follower
      // columns of one identical KKT column.  Empty on a model without
      // twins.
      bool leader_twins_found_ = false;
      std::vector<std::vector<int>> twin_leaders_, twin_followers_;

      // Root dual bound of the latest root heuristic round: a candidate
      // that attains it is optimal, so the remaining root heuristics are
      // skipped.  One writer, KktHeuristics, at the start of each round
      // that measures against it: the callback's dual bound before every
      // root heuristic pass and before a separation round's completion
      // lane runs; the end-of-root bound (DvsDriver::end_of_root_bound)
      // before the end-of-root no-point fallback runs.  Every later reader
      // -- the user heuristics of a separation round, the node runs --
      // sees the latest of these.
      Real root_dual_bound_ = Real(1e300);

      // Whether a run that starts now has a point in hand (the heuristics
      // ledger's account and the report's column): the smallest objective
      // in `round` within kHeuristicPointGap of the root dual bound (no
      // bound: any point; heuristicPointInHand).
      bool point_in_hand(const RoundPoints& round) const;

      // Effective bound of KKT column `col` (the model's when none adopted).
      Real eff_lb(const Highs& model, Index col) const;
      Real eff_ub(const Highs& model, Index col) const;

      // True when `obj` is within the solver's own gap
      // max(opt_gap_tol() * |obj|, mip_abs_gap) of the root dual bound
      // (false without a usable bound or point): every root-primal-stack
      // heuristic skips / stops there (the heur_proves_optimal idiom).
      bool at_root_bound(double obj, const HeuristicOptions& options) const;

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
