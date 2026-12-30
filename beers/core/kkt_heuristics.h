// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics: the dispatcher of the KKT heuristics, driven by
///         the MIP core through MipHeuristicHook (run_heuristics).  It
///         decides what runs at which call point: the root heuristic round
///         on the first root LP point (RootHeuristicPass,
///         root_heuristic_pass.h), the once-per-seed end-of-root re-run and
///         the DVS no-point fallback, the per-separation-round lane, and
///         the node heuristics with the built-ins' warm-up and dry streak.
///         The engines are driver classes, each holding references to its
///         own state and the shared parts only: GreedyDriver
///         (greedy_driver.h), DvsDriver (dvs_driver.h), PadmDriver
///         (padm_driver.h), UserHeuristicHost (user_heuristic_host.h);
///         CandidateInjector (candidate_injector.h) injects, HeuristicReport
///         (heuristic_report.h) prints.
///
///         Component class: KktHeuristics owns no state -- it holds the
///         const KktView of the reformulation it reads and a reference to
///         the HeuristicManager it writes, both handed to it by
///         SolverHeuristics, which instantiates it ephemerally per hook
///         call, and the drivers it builds on them.
///
///         RootHeuristicPass is the one exception and deliberately so: a
///         heuristic ROUND does have state -- the candidate vector, the
///         stop flags, the PADM cut rhs.  It is an object with the round's
///         lifetime, not state on the view.
// -----------------------------------------------------------------------------

#ifndef BEERS_KKT_HEURISTICS_H
#define BEERS_KKT_HEURISTICS_H 1

#include <vector>

// The solver object's types for the user-solution callback (PADM root
// heuristic)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "beers/lp_data/Highs.h"
#pragma clang diagnostic pop

#include "beers/bnb/MipHeuristicHook.h"

// KktModel for its types and KktView; the manager for the
// state the heuristics write; the drivers.
#include <beers/core/bilevel_heuristic.h>
#include <beers/core/candidate_injector.h>
#include <beers/core/dvs_driver.h>
#include <beers/core/greedy_driver.h>
#include <beers/core/heuristic_driver_context.h>
#include <beers/core/heuristic_manager.h>
#include <beers/core/heuristic_report.h>
#include <beers/core/padm_driver.h>
#include <beers/core/user_heuristic_host.h>
#include <beers/core/kkt_model.h>
#include <beers/padm/padm_heuristic.h>

namespace beers
{
  namespace core
  {
    using RelaxationMode = beers::padm_heuristic::RelaxationMode;

    // The component reads the reformulation through its const view (v_)
    // and keeps all heuristic state (options, budget, latches, results
    // table, the node cadences, the cached PADM problem, greedy/rounding
    // engines) on the HeuristicManager (heur_) that SolverHeuristics owns.
    // Each driver it builds gets references to its own slice of that state
    // and the driver context ctx_ (heuristic_driver_context.h): the shared
    // budget, latches, results, options, facts and candidate injector.
    //
    // LIFETIME RULE: instances are EPHEMERAL temporaries built by
    // SolverHeuristics.  Any lambda in these bodies that captures [this] captures
    // the temporary -- today every such lambda is consumed synchronously
    // within its own call (async futures .get() in scope, publish/snapshot
    // passed synchronously), which is why this is sound.  NEVER let one
    // escape the call (stored callback, detached thread): that is a
    // use-after-destroy.  Long-lived callbacks (setup_root_heuristics)
    // stay on SolverHeuristics for exactly this reason.
    class KktHeuristics
    {
    public:
      KktHeuristics(const KktView& v, HeuristicManager& heur)
        : v_(v), heur_(heur),
          injector_(v_, heur_.results),
          report_(v_, heur_.results, heur_.budget, heur_.user.heuristics),
          ctx_{heur_.budget, heur_.latches, heur_.results, heur_.options,
               heur_.facts, injector_},
          greedy_(v_, heur_.greedy, heur_.rounding, ctx_),
          dvs_(v_, heur_.dvs, ctx_, report_),
          padm_(v_, heur_.padm, ctx_),
          user_(v_, heur_.user, ctx_)
      {}

      // The drivers hold references to this object's injector and report.
      KktHeuristics(const KktHeuristics&) = delete;
      KktHeuristics& operator=(const KktHeuristics&) = delete;

      // the reformulation's vocabulary
      using Real          = KktModel::Real;
      using Index         = KktModel::Index;
      using Count         = KktModel::Count;
      using Dimension     = KktModel::Dimension;
      using RealVector    = KktModel::RealVector;

      // ---- Solver-driven heuristic entry (MipHeuristicHook) ----------
      //
      // The MIP core invokes run_heuristics at its native heuristic call
      // points (beers/bnb/MipHeuristicHook.h), publishing the
      // postsolved LP point for each in data_out->mip_solution.  The
      // user-solution callback is not the mechanism -- SolverHeuristics
      // installs an adapter (hook_) through Highs::setMipHeuristicHook --
      // but the injection channel is unchanged: candidates go through
      // data_in->trySolution / setSolution with the solver's certifier
      // installed for the duration of the call.
      void
      run_heuristics(const MipHeuristicCallPoint call_point,
                     const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in);

    private:
      // Adopt the MIP core's effective original-column boxes (published
      // through the hook while complementarity pairs are alive) as the
      // EFFECTIVE KKT bounds = model_ bounds intersected with them, once, at
      // the first call that carries them.  Intersection only: never looser
      // than model_.  The validity argument (every presolve-committed bound
      // is a feasibility consequence while dual reductions are blocked) is
      // stated where they are computed,
      // BranchAndBoundData::computeEffectiveOrigBounds.
      void
      adopt_effective_bounds(const HighsCallbackOutput* data_out);

      // Two published points count as the same SEED when no coordinate
      // moved beyond the MIP feasibility tolerance -- the same test (and
      // tolerance) the publisher applies before offering an alternate root
      // point, so "the seed moved" means the same thing on both sides.
      bool
      seed_differs(const RealVector& a, const RealVector& b) const;

      // kFirstRootLp: the full root portfolio, on the PLAIN root LP optimum
      // before any separation.  Once per solve -- a restart re-enters the
      // root and re-fires this call point, but the portfolio does not run
      // twice (the pre-hook behaviour of the end-of-root latch, kept).
      void
      root_lp_heuristics(const HighsCallbackOutput* data_out,
                         HighsCallbackInput* data_in);

      // kRootDone, the end-of-root timing.  The portfolio has
      // normally already run at kFirstRootLp; "once" is deliberately once
      // per SEED, not once per solve: when root separation MOVED the root
      // point and the solver still has no incumbent, the portfolio gets a
      // second pass from the cut-strengthened vertex (that vertex is what
      // the pre-hook behaviour warm-started from, so instances whose
      // heuristics only succeed there keep succeeding).  With an incumbent,
      // or with an unmoved seed (the no-root-cuts default path), this is a
      // no-op and the solve pays nothing extra.
      void
      root_done_heuristics(const HighsCallbackOutput* data_out,
                           HighsCallbackInput* data_in);

      // kRootSepaRound: the cheap per-round lane, mirroring the native
      // randomizedRounding/shifting that run once per separation round.
      // The MIP side fires this only while no incumbent exists (the gate is
      // the throttle -- no cadence), so on any solve where the portfolio
      // already produced a point this never runs at all.  Producers: the
      // greedy follower COMPLETION and the LP-point rounding -- the two
      // whose cost is a handful of LP solves; PADM stays on the one-shot
      // portfolio passes.  A pair-side face dedup keeps a stalling
      // separation loop from paying twice for the same answer, and the
      // heuristic ledger admits and charges every run.
      void
      sepa_round_heuristics(const HighsCallbackOutput* data_out,
                            HighsCallbackInput* data_in);
      // kRelaxationPoint: the completion on the leader part of a stock
      // heuristic's point that violates a pair, as on a separation round's
      // point (a face already tried is skipped).
      void
      relaxation_point_heuristics(const HighsCallbackOutput* data_out,
                                  HighsCallbackInput* data_in);
      // ONE heuristic round (greedy completion, polish, PADM, the
      // alternate-seed re-runs, the PADM lanes at -j >= 2, DVS, injection,
      // report table) from the point published in data_out->mip_solution.
      // Callers own the latch and the once-per-seed policy above.
      //
      // The round itself is RootHeuristicPass (root_heuristic_pass.h):
      // its run() is the ordered engine calls with the between-engine
      // budget checks between them, and its members are the state those
      // engines share.  This is the one site that builds one and runs it,
      // so the pass object's lifetime is exactly the round's.
      //
      // `user_bits`: which user-heuristic call-point bits take part in this
      // round (HeuristicCallPoint::kRoot for the first-root-LP pass,
      // kRootDone for the end-of-root re-run, both for the defensive
      // first pass at kRootDone).
      void
      run_root_heuristic_pass(const HighsCallbackOutput* data_out,
                              HighsCallbackInput* data_in,
                              unsigned user_bits =
                                unsigned(HeuristicCallPoint::kRoot));

      // kNode: the node-level re-fires (node PADM, the user heuristics'
      // kNode entries) on the published node LP point, at the node query
      // frequency, behind the built-ins' warm-up and dry streak.
      void
      node_heuristics(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in);

      const KktView v_;
      HeuristicManager& heur_;
      // Candidate injection and KKT point assembly (candidate_injector.h).
      CandidateInjector injector_;
      // What the heuristics print (heuristic_report.h).
      HeuristicReport report_;
      // The parts every driver shares (heuristic_driver_context.h).
      HeuristicDriverContext ctx_;
      // The greedy completion and its polish (greedy_driver.h).
      GreedyDriver greedy_;
      // The dual-vertex search (dvs_driver.h).
      DvsDriver dvs_;
      // PADM at the root and at nodes (padm_driver.h).
      PadmDriver padm_;
      // The user heuristics (user_heuristic_host.h).
      UserHeuristicHost user_;
    }; // class KktHeuristics
  } // namespace core
} // namespace beers

#endif
