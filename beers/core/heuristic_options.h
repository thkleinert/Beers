// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicOptions: the options the KKT heuristics run with,
///         resolved once, when SolverHeuristics::setup_root_heuristics sets
///         the heuristic state up: the PADM options the solver passes in,
///         the run's feature controls, the KKT model's tolerances and value
///         limit, the warm-up of the node heuristics, and the settings the
///         heuristics read from the environment.  The heuristics
///         read these settings here only.  One member of HeuristicManager
///         (`options`).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_OPTIONS_H
#define BEERS_HEURISTIC_OPTIONS_H 1

#include "beers/lp_data/Highs.h"

#include <beers/util/feature_controls.h>

#include <cstdint>

namespace beers { namespace core {
  // ---------------------------------------------------------------------
  // PADM root heuristic
  //
  // Called through the MIP solver's heuristic hook (MipHeuristicHook): at
  // the root the MIP side publishes the root LP point (postsolved to the
  // original KKT space), PADM is warm-started from its dual block, and a
  // bilevel feasible PADM point is handed back as the first incumbent.
  // The PADM 1st model is exactly the KKT primal block (x, y) and its
  // 2nd model is exactly the dual block (row duals, lb duals, ub duals),
  // so both directions of the mapping are direct copies.
  // ---------------------------------------------------------------------
  // The PADM options the heuristics keep for the solve.
  struct PadmOptions
  {
    using Real  = double;
    using Count = int;

    bool  root            = true;     //< root PADM runs (bilevel_padm_root)
    int   mode            = 1;        //< stopping mode: 1=first feasible, 2=partial minimum, 3=objective-cut rounds
    Real  initial_penalty = Real(0);  //< 0 => scale-aware default
    Real  time_limit      = Real(0);  //< seconds; 0: the heuristic ledger decides (Options::padm_time_limit; no command-line flag sets it)
    Count max_iteration   = Count(200);
    Count threads         = Count(1);
    int   node_freq       = 0;        //< re-run PADM every K-th open node (0 = no node PADM)
  };

  // What the solver passes to SolverHeuristics::setup_root_heuristics: the
  // PADM options and the time limit the heuristic budget is sized from.
  // The time limit is an input of the setup only: it copies it into
  // HeuristicBudget, which holds and re-bases it; the options keep the
  // PadmOptions part.
  struct PadmRootOptions : PadmOptions
  {
    Real  bnb_time_limit     = Real(3600);   //< -t as given
  };

  struct HeuristicOptions
  {
    using Real = double;

    PadmOptions          padm_root; // as SolverHeuristics was given them
    util::FeatureControlFields features;  // the run's feature controls
    // The KKT model's options (fixed by configure() before the setup; the
    // MIP run changes only the time limit).
    Real feasibility_tol = Real(1e-6);  // mip_feasibility_tolerance
    Real rel_gap = Real(1e-4);          // mip_rel_gap
    Real abs_gap = Real(1e-6);          // mip_abs_gap
    // infinite_bound, or kHighsInf when it is not readable or not positive:
    // the magnitude from which a user-submitted value counts as infinite.
    Real value_limit = kHighsInf;
    // The per-engine parameters of the heuristic ledger (HeuristicLedger,
    // heuristic_budget.h), one home, resolved once: each engine's minimum
    // to start (F) and its own per-call cap (C; +inf: the account
    // decides).  The ledger's own constants (O, q, N) are HeuristicLedger's.
    struct LedgerLimits
    {
      Real completion_floor = Real(1);   // the completion is uncapped
      Real polish_floor = Real(0.1);
      // 5 effort-s at the polish clock's measured scan ratio 1.086
      // (docs/determinism.md, "Size effort budgets from deterministic
      // quantities only")
      Real polish_cap = Real(5) * Real(1.086);
      Real padm_floor = Real(1);         // root, lanes and node: uncapped
      Real dvs_floor = Real(0.05);
      // seeded, root-LP, lifted and lane walks (BEERS_DVS_TIME, a test
      // hook; root_heuristic_pass also skips the root-LP lane when the root
      // LP cost more than 4 of these)
      Real dvs_cap = Real(1);
      Real dvs_nopoint_cap = Real(30);   // the no-point walk
      Real user_floor = Real(0.05);      // the user ledger's calls
      Real clns_floor = Real(0.1);       // the CLNS ladder, one admission
      // the ladder's budget (measured: root optimum 272 -> 277 of 299,
      // run repairwarm-clns1-300)
      Real clns_cap = Real(1);
      // The stock HiGHS heuristics, one admission per call (issue #559):
      // the CLNS values.  The cap is the call's sub-MIP LP iteration limit
      // (beers::util::mip_iteration_limit); a RINS sub-MIP cost about 0.7
      // effort-s in the census.
      Real stock_floor = Real(0.1);
      Real stock_cap = Real(1);
    };
    LedgerLimits limits;

    // The dual-vertex search's walk parameters (the per-call caps are the
    // ledger's: LedgerLimits::dvs_cap and dvs_nopoint_cap).  Fixed at the
    // shipped values, certified with the root primal stack (RootPrimalConfig,
    // beers/bnb/root_primal.hpp).  Budget seconds: effort seconds under
    // BEERS_DETERMINISTIC (the default), wall seconds otherwise.
    struct DvsWalk
    {
      Real dry = Real(0.3);              // root-LP / no-point dry window
      Real seeded_dry = Real(0.03);      // seeded dry window
      Real rootlp_dry_min = Real(0.1);   // relative-window floor
      std::int64_t max_nnz = 10000;      // seeded walk size gate
    };
    DvsWalk dvs;

    // The settings read from the environment (docs/solver_options.md),
    // each with the parser and default of its variable.
    // BEERS_NODE_HEUR_DRY_MAX: consecutive dry Dive callbacks after which
    // the built-in node heuristics latch off (HeuristicLatches); at least 0,
    // and 0 never latches.
    int node_heur_dry_max = 8;
    // BEERS_PADM_PROBE: the fraction of padm-root's budget after which a
    // run that has closed zero ADM alternations is aborted; 0 disarms it.
    Real padm_probe = Real(0.4);
    // BEERS_TEST_PADM_LANES_SEQUENTIAL (a test hook, no feature control):
    // the PADM twin lanes run one after the other on the root pass's
    // timeline.  Read only when bilevel_padm_lanes is on; false otherwise.
    bool padm_lanes_sequential = false;

    // The solver's two gap options -- mip_rel_gap and mip_abs_gap -- read
    // in ONE place each.  RoundPoints::at_bound is the predicate
    // built from them; DVS gets a copy through its Params because it must
    // not reach into the model.  Five scattered readings, one pair of them
    // with a different formula, is how the max(1, |obj|) bug survived in
    // two places at once.
    double opt_gap_tol() const { return double(rel_gap); }   // mip_rel_gap
    double abs_gap_tol() const { return double(abs_gap); }   // mip_abs_gap

    static HeuristicOptions
    resolve(const PadmRootOptions& padm,
            const util::FeatureControlFields& features, const Highs& model);
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_OPTIONS_H
