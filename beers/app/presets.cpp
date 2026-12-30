// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The preset tables for `beers --preset <name>` (presets.h).
///
///         Format: one {"option", "value"} entry per line.  The options are
///         documented in the feature-control table of
///         beers/docs/solver_options.md, whose `literature` column
///         must match the literature preset (ctest beers_presets_documented).
// -----------------------------------------------------------------------------

#include "presets.h"


namespace beers::app
{
  const std::vector<Preset>&
  presets()
  {
    static const std::vector<Preset> kPresets = {
      {
        "literature",
        "literature-only setup: PADM heuristics, SD corner rows, "
        "no compl. cuts",
        {
          // Primal heuristics: root PADM and node PADM only.
          {"bilevel_greedy",                  "off"},
          {"bilevel_rounding",                "off"},
          {"bilevel_dvs_seeded",              "off"},
          {"bilevel_dvs_root_lp",             "off"},
          {"bilevel_dvs_no_point",            "off"},
          {"bilevel_clns",                    "off"},
          {"bilevel_root_dual_overlay",       "off"},
          {"bilevel_padm_lanes",              "off"},
          // Joint duality fixing in the follower presolve.
          {"bilevel_ll_duality_fixing",       "off"},
          // Probing on complementarity pairs in presolve and at the root,
          // pair propagation, reduced-cost tightening (at the root, which
          // includes the probe's own fixing, and at nodes).
          {"bilevel_presolve_compl_probing",  "off"},
          {"bilevel_root_probing",            "off"},
          {"bilevel_root_dual_bounds",        "off"},
          {"bilevel_compl_propagation",       "0"},
          {"bilevel_reduced_cost_tightening", "0"},
          // Lambda machinery in the tree.
          {"bilevel_lambda_probing",          "off"},
          {"bilevel_dual_cleanup",            "off"},
          // The dual repair at fixed primal points: off as it was while
          // the clean-up structure it uses was built only for the clean-up.
          {"bilevel_user_solution_dual_repair", "off"},
          // Strong duality: corner rows only (no EF row, no exact SD row).
          {"bilevel_sd_root_ef",              "off"},
          {"bilevel_sd_exact_row",            "off"},
          // Family-specific cuts.
          {"bilevel_strategy_value_cuts",     "off"},
          // Restarts.
          {"bilevel_pair_restarts",           "off"},
          {"bilevel_mixed_pair_restarts",     "off"},
          // Primal heuristics beyond the literature baseline.
          {"bilevel_candidate_one_opt",       "off"},
          {"bilevel_relaxation_heuristics",   "off"},
          // The node LP vertex as branching point, not the Beers face selector.
          {"bilevel_complementarity_branching_point", "node"},
          // Complementarity intersection cuts off, as -C none (measured
          // faster than root cuts in this setup: litbase-cnone-300 vs
          // litbase-300).
          {"bilevel_compl_root_cuts",         "off"},
          {"bilevel_compl_node_cuts",         "off"},
          // Cuts from the integer columns of a pair model.
          {"bilevel_root_integer_cuts",       "off"},
          // The HiGHS simplex: every interface LP is solved by the
          // HiGHS simplex alone, so the literature arm measures none of
          // the Beers LP engine's work.
          {"bilevel_simplex_solver",          "highs"},
        },
      },
    };
    return kPresets;
  }

  const Preset*
  find_preset(const std::string& name)
  {
    for (const Preset& p : presets())
      if (name == p.name) return &p;
    return nullptr;
  }
} // namespace beers::app
