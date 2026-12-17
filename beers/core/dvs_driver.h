// -----------------------------------------------------------------------------
/// @file
/// @brief  DvsDriver: the dual-vertex search (dual_vertex_search.h) as a
///         KKT heuristic -- the seeded walk from the round's best point
///         and from a PADM lane point, the walks from the root LP point
///         (the root-LP lane of the root heuristic pass, its early no-point
///         fallback and their runs from the leader-lifted root point), their
///         budget, and the fallback's own call at the end of the root.  It holds its
///         own engine state (DvsState), the shared parts of the driver
///         context (heuristic_driver_context.h: budget, latches, results,
///         options, facts, candidate injector) and the report (the
///         fallback injects and prints its table itself).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_DVS_DRIVER_H
#define BEERS_DVS_DRIVER_H 1

#include <cstddef>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "Highs.h"

#include <beers/core/candidate_injector.h>
#include <beers/core/dual_vertex_search.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_driver_context.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_report.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_model.h>

namespace beers
{
  namespace core
  {
    class DvsDriver
    {
    public:
      using Real       = KktModel::Real;
      using Dimension  = KktModel::Dimension;
      using RealVector = KktModel::RealVector;

      DvsDriver(const KktView& v, DvsState& dvs,
                const HeuristicDriverContext& ctx, HeuristicReport& report)
        : v_(v), dvs_(dvs), budget_(ctx.budget), latches_(ctx.latches),
          results_(ctx.results), options_(ctx.options), facts_(ctx.facts),
          injector_(ctx.injector), report_(report)
      {}

      // Dual-vertex search (bilevel_dvs_seeded, default on): pivot walk on the
      // follower's dual polyhedron from the best integral candidate among
      // cands[first..] whose objective is strictly below `beat`
      // (beers/core/dual_vertex_search.h).  Pushes a `tag` candidate and
      // a `row` table row ("[dvs-seeded]" / "dvs-seeded" from the chain,
      // "[dvs-lane]" / "dvs-lane" from a PADM lane point).  `round`: the
      // points of the round, for the ledger's admission (dvs_call).
      void
      dvs_root(std::vector<HeurCandidate>& cands,
               const HighsCallbackOutput* data_out,
               const RoundPoints& round,
               std::size_t first = 0,
               Real beat = std::numeric_limits<Real>::infinity(),
               const char* tag = "[dvs-seeded]",
               const char* row = "dvs-seeded");
      // The root dual bound DVS may stop at (-inf when there is none).
      double dvs_stop_obj() const;
      // Deterministic-effort vs wall budget of a DVS call (det_effort()).
      void dvs_budget_mode(DualVertexSearch::Params& P,
                           const HighsCallbackOutput* data_out) const;
      // One DVS call on `z` (seeded when z_obj < inf, root-LP walk with the
      // feasibility phase otherwise): the ledger's admission on the points
      // of `round`, budget clamp, run, candidate `tag`, heuristics-table
      // `row`, cost line.  False when no budget was left.
      bool dvs_call(std::vector<HeurCandidate>& cands,
                    const HighsCallbackOutput* data_out,
                    const RoundPoints& round,
                    DualVertexSearch::Params& P, const RealVector& z,
                    double z_obj, const char* tag, const char* row,
                    const char* src_tag = nullptr);
      // DVS seeded from the ROOT LP point instead of a feasible candidate
      // (min-gap vertex at the root LP = follower dual optimum at its
      // leader; elastic-gap feasibility phase when that pattern's pinned LP
      // is infeasible), so it can produce a first point.  row "dvs-rootlp":
      // bilevel_dvs_root_lp, a portfolio lane AHEAD of PADM; row "dvs-nopoint":
      // bilevel_dvs_no_point (end of root, or early after a lane whose cold
      // start ran out) with a large cap, start presolve and dual-start IPM,
      // when the root portfolio found nothing.  Once per solve: its caller
      // runs it when end_of_root_nopoint_due, after recording
      // end_of_root_bound as the root dual bound.  The run is admitted on
      // the tree's incumbent alone.
      void
      dvs_nopoint(const HighsCallbackOutput* data_out,
                  HighsCallbackInput* data_in);
      // The root dual bound of the end-of-root fallback: the end-of-root
      // bound when it is finite (at least as tight as the first root LP's;
      // the fallback stops at it, to the solver's gap), else the root dual
      // bound in the facts.
      Real end_of_root_bound(const HighsCallbackOutput* data_out) const;
      // The fallback's per-call cap (HeuristicOptions::LedgerLimits).
      double dvs_nopoint_cap() const;

      // The round state of the root heuristic pass (root_heuristic_pass.h)
      // that the root-LP lane reads and writes.  The pass owns all of it:
      // its candidates and its points over them (the quality-aware point
      // in hand, HeuristicFacts::point_in_hand, and the best objective in
      // hand), and the pass's at-bound test that puts a candidate through
      // the MIP side's gate.
      struct RootLpLaneRound
      {
        std::vector<HeurCandidate>& cands;
        const RoundPoints& points;   // the round's points over `cands`
        bool& stopped_at_bound;      // read, and latched by the lane
        const bool& stop;            // the pass's deadline latch
        bool& lane_ran;              // a lane run spent the wall clock
        const RealVector* lifted;    // the leader-lifted root point, or null
        std::function<bool()> proves_optimal;
      };
      // The root-LP lane (bilevel_dvs_root_lp) of the root heuristic pass,
      // between its first budget check and PADM: the root-LP walk, its
      // re-run from the leader-lifted root point, the early no-point
      // fallback (early_nopoint_due) and its lifted re-run.
      void
      dvs_rootlp_lane(const HighsCallbackOutput* data_out,
                      RootLpLaneRound& r);
      // The early no-point fallback inside the root-LP lane is due: the
      // fallback is on, the lane left no point (`lane_left_no_point`), the
      // pass holds no point good enough to stop on (`points`), the once-per-solve
      // fallback has not run, and the cold start ran out -- the lane was
      // skipped for the root LP's cost, or the walk ended on
      // `rootlp_result` "gap-lp-fail" or "dual-start-fail" (the engine
      // reports its end as this string only).  The latch is the caller's
      // to set, when the run starts.
      bool
      early_nopoint_due(bool skip_root_cost,
                        const std::string& rootlp_result,
                        bool lane_left_no_point,
                        const RoundPoints& points) const;
      // The end-of-root no-point fallback (dvs_nopoint) is due: the
      // fallback is on and has not run; it CLAIMS the once-per-solve latch
      // before the point test, then is due only when the tree holds no
      // incumbent and (after_pass) the root pass found no point.
      bool
      end_of_root_nopoint_due(const HighsCallbackOutput* data_out,
                              bool after_pass);
      // `seed`: the root point to walk from (null: heur_root_seed_);
      // `round`: the points of the round (dvs_call).
      void
      dvs_from_rootlp(std::vector<HeurCandidate>& cands,
                 const HighsCallbackOutput* data_out,
                 const RoundPoints& round, double cap, bool presolve,
                 bool ipm, const char* row,
                 const RealVector* seed = nullptr);


      // The effective bounds were adopted (KktHeuristics::
      // adopt_effective_bounds): a DVS instance built before is reset and
      // rebuilt on its next call with them.
      void
      adopt_effective_bounds();

    private:
      const KktView v_;
      DvsState& dvs_;
      HeuristicBudget& budget_;
      HeuristicLatches& latches_;
      HeuristicResults& results_;
      const HeuristicOptions& options_;
      HeuristicFacts& facts_;
      CandidateInjector& injector_;
      HeuristicReport& report_;
    }; // class DvsDriver
  } // namespace core
} // namespace beers

#endif // BEERS_DVS_DRIVER_H
