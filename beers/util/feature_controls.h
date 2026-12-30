// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The solver's feature controls: one on/off option (or bit mask,
///         or the name of a registered implementation, or one of a fixed
///         list of values) per feature,
///         registered as ordinary options of the solver object.
///
///         FeatureControlFields is a base of BeersOptionsStruct, so every
///         BeersOptions copy (sub-MIPs, saved options) carries the fields,
///         and a read site uses the plain form `options_mip_->bilevel_x`.
///         The table in beers/lp_data/FeatureControlTable.cpp lists every
///         control once: its option record, the banner rows
///         (beers/core/feature_control_banner.cpp) and the documentation
///         check (ctest beers_unit_feature_controls_docs) are all derived
///         from it.  The default of a control is the member initializer below
///         and nothing else.
///
///         Adding a control: one field here, one row in the table, one row
///         in the feature-control table of
///         beers/docs/solver_options.md.
// -----------------------------------------------------------------------------

#ifndef BEERS_UTIL_FEATURE_CONTROLS_H
#define BEERS_UTIL_FEATURE_CONTROLS_H 1

#include <string>

#include "util/HighsInt.h"

namespace beers { namespace util {
  /// One field per control, named as its option.  Defaults are the member
  /// initializers.
  struct FeatureControlFields
  {
    // Bilevel presolve and model build (read before the KKT model exists).
    bool bilevel_presolve_upper_level = true;
    bool bilevel_presolve_lower_level = true;
    bool bilevel_ll_duality_fixing = true;
    bool bilevel_ll_dead_rows = true;
    bool bilevel_ll_elastic_chain = true;
    bool bilevel_ll_dominated_bounds = true;
    bool bilevel_ll_empty_d_rows = true;
    bool bilevel_follower_unboundedness_check = true;
    bool bilevel_derived_dual_bounds = true;
    bool bilevel_strategy_value_cuts = false;
    bool bilevel_sd_exact_row = true;
    bool bilevel_sd_capacity_bounds = true;
    // Primal heuristics.
    bool bilevel_root_heuristics = true;
    bool bilevel_greedy = true;
    bool bilevel_rounding = true;
    bool bilevel_padm_root = true;
    bool bilevel_padm_node = true;
    bool bilevel_padm_lanes = true;
    bool bilevel_dvs_seeded = true;
    bool bilevel_dvs_root_lp = true;
    bool bilevel_dvs_no_point = true;
    bool bilevel_clns = true;
    bool bilevel_relaxation_heuristics = true;
    bool bilevel_root_dual_overlay = true;
    bool bilevel_plain_optimum_seed = true;
    bool bilevel_user_solution_dual_repair = true;
    // Complementarity rules inside presolve (Presolver).
    bool bilevel_presolve_compl_tightening = true;
    bool bilevel_presolve_compl_redundancy = true;
    bool bilevel_presolve_compl_prescan = true;
    bool bilevel_presolve_compl_dual_fixing = true;
    bool bilevel_presolve_compl_probing = true;
    // MIP solver.
    bool bilevel_root_probing = true;
    bool bilevel_root_dual_bounds = true;
    bool bilevel_parallel_root_probe = true;
    bool bilevel_leverage_branching = true;
    bool bilevel_lambda_probing = true;
    HighsInt bilevel_compl_propagation = 5;
    HighsInt bilevel_reduced_cost_tightening = 3;
    bool bilevel_dual_cleanup = true;
    bool bilevel_pair_restarts = true;
    bool bilevel_mixed_pair_restarts = true;
    bool bilevel_candidate_one_opt = true;
    bool bilevel_root_lp_race = true;
    bool bilevel_parallel_tree = true;
    // Simplex solver: "beers-lp" (the Beers LP engine) or "highs" (the
    // HiGHS simplex alone).
    std::string bilevel_simplex_solver = "beers-lp";
    bool bilevel_node_lp_cold_solves = true;
    bool bilevel_node_lp_padm_blocks = true;
    std::string bilevel_node_relaxation = "default";
    // Cuts.
    bool bilevel_compl_root_cuts = true;
    bool bilevel_compl_node_cuts = false;
    bool bilevel_cut_use_detector = true;
    bool bilevel_node_cut_globalization = true;
    bool bilevel_bound_product_cuts = true;
    bool bilevel_root_integer_cuts = true;
    // Strong duality root block.
    bool bilevel_sd_root_block = true;
    bool bilevel_sd_root_corners = true;
    bool bilevel_sd_root_ef = true;
  };

  /// The complementarity cut lanes the two cut controls select, as the
  /// separator reads them: any lane at all, the root lane, the node lane.
  /// Both controls off (-C none) switches separation off but keeps the root
  /// lane's flag set, so the root separation loop keeps its 25-round stall
  /// limit and its bound-stall exit exactly as -C none always had them.
  inline bool compl_cuts_enabled(const FeatureControlFields& f)
  { return f.bilevel_compl_root_cuts || f.bilevel_compl_node_cuts; }
  inline bool compl_root_cuts_lane(const FeatureControlFields& f)
  { return f.bilevel_compl_root_cuts || !f.bilevel_compl_node_cuts; }
  inline bool compl_node_cuts_lane(const FeatureControlFields& f)
  { return f.bilevel_compl_node_cuts; }

  /// True iff the run selects the Beers LP engine as its simplex solver
  /// (bilevel_simplex_solver=beers-lp).
  inline bool beers_lp_selected(const FeatureControlFields& f)
  { return f.bilevel_simplex_solver == "beers-lp"; }
}} // namespace beers::util

#endif // BEERS_UTIL_FEATURE_CONTROLS_H
