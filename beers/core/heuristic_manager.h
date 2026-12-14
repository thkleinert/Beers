// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicManager: every piece of ROOT/NODE heuristic state the KKT
///         solve carries.  KktHeuristics is a stateless behaviour view, so
///         this struct owns all of it, in parts:
///           budget    the time/effort budget accounting (heuristic_budget.h)
///           latches   the one-shot latches: which engines are on, which
///                     have run, the node kill switch (heuristic_latches.h)
///           results   the root heuristics table (heuristic_results.h)
///           padm, greedy, rounding, dvs, user
///                     the state of one engine each
///                     (heuristic_engine_state.h)
///         and next to them the run's options and the instance facts every
///         engine reads (effective bounds, leader twins, root dual bound).
///
///         The heuristics remain KKT-SPECIFIC by nature, not by accident:
///         every candidate is a KKT-space vector [x, y | lambda, mu] in the
///         reformulation's exact column layout, injection goes through the
///         KKT MIP's acceptance gate, and greedy must package duals onto
///         the model's C1.d representatives.  Generic MIP heuristics live
///         inside HiGHS itself.
///
///         SolverHeuristics (solver_heuristics.h) owns one HeuristicManager
///         (`heur_`) and re-exports the nested types (PadmRootOptions,
///         HeurResult).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_MANAGER_H
#define BEERS_HEURISTIC_MANAGER_H 1

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <deque>
#include <exception>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

#include "Highs.h"
#include "beers/lp_iface/BeersObjectLp.h"

#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_heuristic.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/core/dual_vertex_search.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_results.h>
#include <beers/util/det_effort.hpp>
#include <beers/util/env_flag.hpp>
#include <beers/data/instance_data.h>
#include <beers/padm/padm_heuristic.h>
#include <beers/padm/padm_reformulation.h>

namespace beers { namespace core {

  struct HeuristicManager
  {
    using Real        = double;
    using Index       = int;
    using Count       = int;
    using RealVector  = std::vector<Real>;
    using InstanceData =
      beers::util::InstanceData;
    using PadmProblem =
      beers::padm_heuristic::PadmReformulation;
    using GreedyHeuristic = greedy::BilevelGreedy;

      // ---------------------------------------------------------------------
      // PADM root heuristic
      //
      // Registered as a HiGHS user-solution callback: at the end of root-node
      // evaluation the fork publishes the root LP point (postsolved to the
      // original KKT space), PADM is warm-started from its dual block, and a
      // bilevel feasible PADM point is handed back as the first incumbent.
      // The PADM 1st model is exactly the KKT primal block (x, y) and its
      // 2nd model is exactly the dual block (row duals, lb duals, ub duals),
      // so both directions of the mapping are direct copies.
      // ---------------------------------------------------------------------


      struct PadmRootOptions
      {
        bool  root            = true;     //< root PADM runs (bilevel_padm_root)
        int   mode            = 1;        //< stopping mode: 1=first feasible, 2=partial minimum, 3=objective-cut rounds
        Real  initial_penalty = Real(0);  //< 0 => scale-aware default
        Real  time_limit      = Real(0);  //< seconds; 0 => 10% of the B&B time limit
        Count max_iteration   = Count(200);
        //< -t as given: SolverHeuristics::setup_root_heuristics copies the
        //< two into HeuristicBudget, which owns and re-bases them; every
        //< reader reads them there.
        Real  bnb_time_limit  = Real(3600);
        Real  nominal_time_limit = Real(3600);
        Count threads         = Count(1);
        int   node_freq       = 0;        //< re-run PADM every K-th open node (0 = no node PADM)
      };

      PadmRootOptions padm_opts_;

      // Decide which root engines run and under what gates, from the
      // instance's coupling shape and the PADM options.  Call once, before
      // the first hook fire.  Every value it writes is this struct's own
      // state; the reformulation only supplies the instance.
      void
      configure_root_engines(const InstanceData& data,
                             const PadmRootOptions& opts,
                             const FeatureControlFields& features);
      // The run's feature controls, as configure_root_engines received them.
      FeatureControlFields features_;
      // EFFECTIVE KKT bounds: model_'s column bounds intersected with the
      // presolved boxes the MIP core publishes through the hook
      // (HighsCallbackOutput::effective_col_lower/upper), adopted once, at
      // the first call that carries them (KktHeuristics::adopt_effective_bounds).
      // Empty until then; every reader falls back to model_.
      RealVector eff_lb_, eff_ub_;
      // Leader/follower twin classes of the KKT model, found once by
      // KktHeuristics::leader_lift: per class the leader and the follower
      // columns of one identical KKT column.  Empty on a model without twins.
      bool leader_twins_found_ = false;
      std::vector<std::vector<int>> twin_leaders_, twin_followers_;

      // Root dual bound as of the root-heuristic callback: a candidate that
      // attains it is optimal, so the remaining root heuristics are skipped.
      Real root_dual_bound_ = Real(1e300);

      HeuristicBudget  budget;
      HeuristicLatches latches;
      HeuristicResults results;
      using HeurResult = HeuristicResults::HeurResult;

      PadmState          padm;
      GreedyState        greedy;
      RoundingState      rounding;
      DvsState           dvs;
      UserHeuristicState user;

      // Sum of the per-engine wall accumulators, i.e. total node-heur
      // wall so far.  Cheap to recompute from the existing *_secs_ members.
      Real node_heur_wall() const
      { return padm.padm_node_.secs; }

      int  sc_diag_nodes_ = 0;             // strat-cut diagnostic node counter
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_MANAGER_H
