/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_data/FeatureControlTable.cpp
 * @brief The feature-control table (FeatureControlTable.h) and the functions
 * derived from it.
 */
#include "beers/lp_data/FeatureControlTable.h"

#include <algorithm>

#include "beers/node/node_relaxation_registry.h"
#include "lp_data/HighsOptions.h"

namespace beers
{
  namespace
  {
    using F = util::FeatureControlFields;

    FeatureControl
    on_off(const char* name, bool F::*field, const char* description,
           const char* replaces, const char* requires = "",
           bool parallel = false)
    {
      return {name, FeatureControlType::kBool, field, nullptr, nullptr, 0,
              description, replaces, requires, parallel, nullptr, false};
    }

    FeatureControl
    mask(const char* name, HighsInt F::*field, HighsInt max,
         const char* description, const char* replaces,
         const char* requires = "")
    {
      return {name, FeatureControlType::kMask, nullptr, field, nullptr, max,
              description, replaces, requires, false, nullptr, false};
    }

    FeatureControl
    selector(const char* name, std::string F::*field, const char* description,
             std::vector<std::string> (*known_values)())
    {
      return {name, FeatureControlType::kString, nullptr, nullptr, field, 0,
              description, "", "", false, known_values, false};
    }

    // A string control whose values are exactly `values()`: any other
    // value is an options error.
    FeatureControl
    choice(const char* name, std::string F::*field, const char* description,
           std::vector<std::string> (*values)())
    {
      return {name, FeatureControlType::kString, nullptr, nullptr, field, 0,
              description, "", "", false, values, true};
    }

    std::vector<std::string>
    simplex_solvers()
    {
      return {"beers-lp", "highs"};
    }

    // What a node-LP control needs: the Beers LP engine as the simplex
    // solver.
    const char* const kNeedsBeersLp = "bilevel_simplex_solver=beers-lp";
  } // namespace

  const std::vector<FeatureControl>&
  feature_controls()
  {
    static const std::vector<FeatureControl> kControls = {
      // Bilevel presolve and model build.
      on_off("bilevel_presolve_upper_level",
             &F::bilevel_presolve_upper_level,
             "Upper-level presolve: FBBT on the leader rows, tightening leader "
             "boxes before the follower certificates read them",
             "HBS_UL_PRESOLVE HBS_UL_FBBT"),
      on_off("bilevel_presolve_lower_level",
             &F::bilevel_presolve_lower_level,
             "Lower-level presolve: the follower-only reductions below "
             "(bilevel_ll_*); off runs none of them",
             "HBS_LL_PRESOLVE"),
      on_off("bilevel_ll_duality_fixing", &F::bilevel_ll_duality_fixing,
             "Lower-level presolve: duality fixing of follower variables",
             "HBS_LL_DUALITY_FIX", "bilevel_presolve_lower_level"),
      on_off("bilevel_ll_dead_rows", &F::bilevel_ll_dead_rows,
             "Lower-level presolve: interval FBBT on the follower rows, dead "
             "and forced rows and bound releases",
             "HBS_LL_DEADROWS", "bilevel_presolve_lower_level"),
      on_off("bilevel_ll_elastic_chain", &F::bilevel_ll_elastic_chain,
             "Lower-level presolve: elastic-chain multiplier pins",
             "HBS_LL_ELASTIC", "bilevel_presolve_lower_level"),
      on_off("bilevel_ll_dominated_bounds", &F::bilevel_ll_dominated_bounds,
             "Lower-level presolve: follower bounds implied by a singleton row "
             "drop their pairs",
             "HBS_LL_DOMBOUND", "bilevel_presolve_lower_level"),
      on_off("bilevel_ll_empty_d_rows", &F::bilevel_ll_empty_d_rows,
             "Lower-level presolve: follower rows without follower variables "
             "are pinned",
             "HBS_LL_EMPTY_D", "bilevel_presolve_lower_level"),
      on_off("bilevel_follower_unboundedness_check",
             &F::bilevel_follower_unboundedness_check,
             "Recession LP on the original follower: a follower that is "
             "unbounded for some leader proves the bilevel problem infeasible",
             "--check-follower-unboundedness --no-check-follower-unboundedness"),
      on_off("bilevel_derived_dual_bounds", &F::bilevel_derived_dual_bounds,
             "Closed-form multiplier upper bounds for singleton "
             "leader-coupled follower rows",
             "HBS_LAMBDA_DERIVED"),
      on_off("bilevel_strategy_value_cuts", &F::bilevel_strategy_value_cuts,
             "Strategy-value root cuts on the consensus interdiction family",
             "HBS_STRATEGY_CUTS"),
      on_off("bilevel_sd_exact_row", &F::bilevel_sd_exact_row,
             "Exact strong-duality rows where the linking leader columns are "
             "binary and the coupled follower duals are bounded",
             "HBS_SD_EXACT"),
      on_off("bilevel_sd_capacity_bounds", &F::bilevel_sd_capacity_bounds,
             "Lazy capacity-bound tightening of the exact strong-duality "
             "row's McCormick rows",
             "HBS_SD_CAPBOUND_LAZY", "bilevel_sd_exact_row"),
      // Primal heuristics.
      on_off("bilevel_root_heuristics", &F::bilevel_root_heuristics,
             "Every built-in bilevel root heuristic (greedy, rounding, root "
             "PADM and its lanes, the dual-vertex searches, complementarity "
             "RINS, the root lambda overlay); node PADM, the MIP heuristics "
             "and user heuristics are not affected",
             "--no-builtin-root-heur"),
      on_off("bilevel_greedy", &F::bilevel_greedy,
             "Greedy follower-response completion of the root point",
             "HBS_GREEDY", "bilevel_root_heuristics"),
      on_off("bilevel_rounding", &F::bilevel_rounding,
             "LP-point rounding: side-fix and polish of the greedy root "
             "candidates",
             "HBS_ROUND", "bilevel_root_heuristics bilevel_greedy"),
      on_off("bilevel_padm_root", &F::bilevel_padm_root,
             "PADM at the root (its stopping mode is -P)",
             "-P HBS_PADM", "bilevel_root_heuristics"),
      on_off("bilevel_padm_node", &F::bilevel_padm_node,
             "PADM from the LP point of every 50th evaluated open node",
             "HBS_PADM_NODE"),
      on_off("bilevel_padm_lanes", &F::bilevel_padm_lanes,
             "Two cold PADM twin lanes beside the root chain, on spare "
             "threads only",
             "HBS_PADM_LANES", "bilevel_root_heuristics bilevel_padm_root", true),
      on_off("bilevel_dvs_seeded", &F::bilevel_dvs_seeded,
             "Dual-vertex search seeded from the root chain's best point",
             "HBS_DVS", "bilevel_root_heuristics"),
      on_off("bilevel_dvs_root_lp", &F::bilevel_dvs_root_lp,
             "Dual-vertex search lane from the root LP point",
             "HBS_DVS_ROOTLP", "bilevel_root_heuristics"),
      on_off("bilevel_dvs_no_point", &F::bilevel_dvs_no_point,
             "Dual-vertex search in feasibility mode when the root has no "
             "point",
             "HBS_DVS_NOPOINT", "bilevel_root_heuristics"),
      on_off("bilevel_clns", &F::bilevel_clns,
             "Complementarity RINS at the root: a ladder of sub-searches "
             "around the incumbent with pinned pair sides",
             "HBS_CLNS", "bilevel_root_heuristics"),
      on_off("bilevel_root_dual_overlay", &F::bilevel_root_dual_overlay,
             "Root lambda overlay: the dual clean-up's canonical duals on "
             "the root LP point, tried as an incumbent",
             "HBS_ROOT_OVERLAY", "bilevel_root_heuristics"),
      on_off("bilevel_plain_optimum_seed", &F::bilevel_plain_optimum_seed,
             "The strong-duality root block's first LP optimum (presolved "
             "model and corner rows) as a second seed of the root "
             "heuristics; it exists only where an aggregated row was "
             "appended",
             "HBS_SD_DUAL_SEED", "bilevel_sd_root_block bilevel_sd_root_ef"),
      on_off("bilevel_user_solution_dual_repair",
             &F::bilevel_user_solution_dual_repair,
             "Re-derive the duals of a rejected heuristic point at its fixed "
             "primal part and certify it again",
             "HBS_USERSOL_DUAL_REPAIR"),
      // Complementarity rules inside HiGHS presolve.
      on_off("bilevel_presolve_compl_tightening",
             &F::bilevel_presolve_compl_tightening,
             "Presolve: complementarity bound tightening (the scratch FBBT "
             "pass, the finite member upper bounds, the pair-rule fixpoint "
             "and the free-dual upper bounds); the pair release always runs",
             ""),
      on_off("bilevel_presolve_compl_redundancy",
             &F::bilevel_presolve_compl_redundancy,
             "Presolve: release a pair whose dual is vacuous (C5)",
             "HBS_COMPL_REDUNDANCY"),
      on_off("bilevel_presolve_compl_prescan",
             &F::bilevel_presolve_compl_prescan,
             "Presolve: up-front complementarity infeasibility prescan (C6)",
             "HBS_COMPL_PRESCAN"),
      on_off("bilevel_presolve_compl_dual_fixing",
             &F::bilevel_presolve_compl_dual_fixing,
             "Presolve: dual fixing of columns outside every pair and pair "
             "row",
             "HBS_COMPL_DUALFIX"),
      on_off("bilevel_presolve_compl_probing",
             &F::bilevel_presolve_compl_probing,
             "Presolve: complementarity probing (both sides tentatively "
             "zero, common bounds committed)",
             "HBS_PRESOLVE_COMPL_PROBING"),
      // MIP solver.
      on_off("bilevel_root_probing", &F::bilevel_root_probing,
             "Cutoff-driven pair probing at the root (column pairs and row "
             "pins, LP-backed) while the tree is empty",
             "HIGHS_COMPL_PROBE"),
      on_off("bilevel_leverage_branching", &F::bilevel_leverage_branching,
             "Leverage-promoted branching: pairs the root probe found with a "
             "large gap on both sides are offered to branching first",
             "HBS_BRANCH_LEVERAGE_MAX", "bilevel_root_probing"),
      on_off("bilevel_parallel_root_probe", &F::bilevel_parallel_root_probe,
             "The root probe's pass fanned out over the spare threads",
             "", "bilevel_root_probing", true),
      on_off("bilevel_lambda_probing", &F::bilevel_lambda_probing,
             "Lambda-side node probing: at each node, probe the dual member "
             "of the most promising complementarity pairs and pin the side "
             "the probe refutes",
             "HBS_LAMBDA_PROBE"),
      mask("bilevel_compl_propagation", &F::bilevel_compl_propagation, 7,
           "Complementarity propagation in the domain, bit mask: 1 = a "
           "positive primal member zeroes its dual, 2 = a nonbinding row "
           "residual zeroes its dual, 4 = a positive dual pins its row "
           "active; 0 = off",
           "HIGHS_COMPL_PROP"),
      mask("bilevel_reduced_cost_tightening",
           &F::bilevel_reduced_cost_tightening, 3,
           "Cutoff-driven reduced-cost tightening of pair members, bit "
           "mask: 1 = at the root (the root replay and the root probe's "
           "own reduced-cost fixing; without bit 1, as with 0 or 2, the "
           "probe fixes nothing by reduced cost), 2 = at the nodes; 0 = off",
           "HIGHS_COMPL_REDCOST HBS_PROBE_REDCOST"),
      on_off("bilevel_dual_cleanup", &F::bilevel_dual_cleanup,
             "Dual clean-up: canonical (min-gap) duals for pair branching at "
             "every branching node",
             "HBS_LAMBDA_CLEANUP"),
      on_off("bilevel_pair_restarts", &F::bilevel_pair_restarts,
             "Restart on a large tree improvement of the incumbent "
             "(pure-pair models; needs mip_allow_restart and presolve)",
             "HBS_PAIR_RESTART"),
      on_off("bilevel_mixed_pair_restarts", &F::bilevel_mixed_pair_restarts,
             "Restart on a large tree improvement of the incumbent on "
             "pair models with integer columns (-r mip-lp, or exact "
             "strong-duality rows), "
             "while under 0.1 of the tree weight is pruned (cap chosen on "
             "the issue #87 panel)",
             ""),
      on_off("bilevel_guessed_cutoff_submip",
             &F::bilevel_guessed_cutoff_submip,
             "Sub-MIP of the whole model under a guessed objective bound "
             "halfway between the dual bound and the cutoff, on the solve's "
             "LP work schedule, and the restart its point asks for (pair "
             "models with integer columns: -r mip-lp, or exact "
             "strong-duality rows)",
             ""),
      on_off("bilevel_candidate_one_opt", &F::bilevel_candidate_one_opt,
             "Before a candidate point is offered, move every costed integer "
             "column outside the complementarity pairs and pair rows to its "
             "cheaper bound as far as its rows allow; the point as given "
             "follows when the moved one is rejected (pair models, main MIP)",
             ""),
      on_off("bilevel_root_lp_race", &F::bilevel_root_lp_race,
             "Race the first root LP's dual simplex against an IPX lane "
             "on a spare thread",
             "HBS_ROOT_RACE", "", true),
      on_off("bilevel_parallel_tree", &F::bilevel_parallel_tree,
             "Parallel tree search on spare threads",
             "--serial-tree --parallel-tree", "", true),
      // Simplex solver.
      choice("bilevel_simplex_solver", &F::bilevel_simplex_solver,
             "Simplex solver: \"beers-lp\" (the Beers LP engine, a sparse "
             "dual simplex, answers every simplex solve, with the routes of "
             "the node, root, probe, cleanup, dive, heuristic and PADM-block "
             "LPs) or \"highs\" (every LP goes to the built-in HiGHS "
             "simplex alone)",
             &simplex_solvers),
      on_off("bilevel_node_lp_cold_solves",
             &F::bilevel_node_lp_cold_solves,
             "Node-LP engine: the first solve of the main MIP's root LP "
             "after a model load goes to the engine, behind the LP presolve "
             "when the solve runs with it",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_padm_blocks",
             &F::bilevel_node_lp_padm_blocks,
             "Node-LP engine: the continuous linear block LPs of the PADM "
             "heuristic go to the engine",
             "", kNeedsBeersLp),
      selector("bilevel_node_relaxation", &F::bilevel_node_relaxation,
               "Node relaxation of the tree search: a name registered with "
               "beers::registerNodeRelaxation (beers/node); \"default\" is "
               "the joint LP",
               &beers::registeredNodeRelaxations),
      // Cuts.
      on_off("bilevel_compl_root_cuts", &F::bilevel_compl_root_cuts,
             "Complementarity intersection cuts at the root (global cut "
             "pool, multi-round root separation)",
             "-C"),
      on_off("bilevel_compl_node_cuts", &F::bilevel_compl_node_cuts,
             "Complementarity intersection cuts at the tree nodes (locally "
             "valid)",
             "-C"),
      // No declared dependency: the detector measures every node
      // separation round, which runs with node cuts off too (the global
      // pool's root cuts), and its "yes" acts on the parallel plunge
      // without node cuts; at one thread without node cuts it has no
      // consumer, which the registry cannot express.
      on_off("bilevel_cut_use_detector", &F::bilevel_cut_use_detector,
             "Cut-usefulness detector: decides once from the node separation "
             "rounds whether they lift the bound; no stops the node cuts",
             ""),
      on_off("bilevel_node_cut_globalization",
             &F::bilevel_node_cut_globalization,
             "Shifted-apex globally valid variants of the accepted node cuts "
             "enter the global cut pool",
             "HIGHS_COMPL_GLOBALIZE", "bilevel_compl_node_cuts"),
      on_off("bilevel_bound_product_cuts", &F::bilevel_bound_product_cuts,
             "Bound-product cuts on pairs with finite bounds on both sides "
             "(node lane only)",
             "HIGHS_COMPL_BPC", "bilevel_compl_node_cuts"),
      // Strong duality root block.
      on_off("bilevel_sd_root_block", &F::bilevel_sd_root_block,
             "Strong-duality root block: the aggregated rows appended to the "
             "model at the root",
             "HBS_SD_AGGREGATE_ROWS"),
      on_off("bilevel_sd_root_corners", &F::bilevel_sd_root_corners,
             "Strong-duality root block: one regime-corner row per facet "
             "family",
             "HBS_SD_AGGREGATE_CORNERS", "bilevel_sd_root_block"),
      on_off("bilevel_sd_root_ef", &F::bilevel_sd_root_ef,
             "Strong-duality root block: the extended-formulation row (and "
             "the block's first root LP, whose optimum decides whether the "
             "extended formulation is solved)",
             "HBS_SD_AGGREGATE_EF", "bilevel_sd_root_block"),
    };
    return kControls;
  }

  const FeatureControl*
  find_feature_control(const std::string& name)
  {
    for (const FeatureControl& c : feature_controls())
      if (name == c.name) return &c;
    return nullptr;
  }

  namespace
  {
    // set_simplex_solver_process_default ("": the built-in default)
    std::string& simplex_solver_process_default()
    {
      static std::string value;
      return value;
    }
  }  // namespace

  void set_simplex_solver_process_default(const std::string& value)
  {
    simplex_solver_process_default() = value;
  }

  void
  register_feature_control_records(std::vector<OptionRecord*>& records,
                                   util::FeatureControlFields& fields)
  {
    static const util::FeatureControlFields kDefaults;
    const bool advanced = false;
    for (const FeatureControl& c : feature_controls())
      {
        if (c.type == FeatureControlType::kBool)
          records.push_back(new OptionRecordBool(
              c.name, c.description, advanced, &(fields.*c.bool_field),
              kDefaults.*c.bool_field));
        else if (c.type == FeatureControlType::kString)
          {
            const std::string& pinned = simplex_solver_process_default();
            const bool solver =
                c.string_field == &util::FeatureControlFields::bilevel_simplex_solver;
            records.push_back(new OptionRecordString(
                c.name, c.description, advanced, &(fields.*c.string_field),
                solver && !pinned.empty() ? pinned
                                          : kDefaults.*c.string_field));
          }
        else
          records.push_back(new OptionRecordInt(
              c.name, c.description, advanced, &(fields.*c.mask_field),
              HighsInt{0}, kDefaults.*c.mask_field, c.mask_max));
      }
  }

  std::string
  feature_control_value(const util::FeatureControlFields& fields,
                        const FeatureControl& control)
  {
    if (control.type == FeatureControlType::kBool)
      return fields.*control.bool_field ? "on" : "off";
    if (control.type == FeatureControlType::kString)
      return fields.*control.string_field;
    return std::to_string((long long)(fields.*control.mask_field));
  }

  std::string
  feature_control_default(const FeatureControl& control)
  {
    static const util::FeatureControlFields kDefaults;
    return feature_control_value(kDefaults, control);
  }

  std::vector<std::pair<std::string, std::string>>
  simplex_solver_controls(const util::FeatureControlFields& fields)
  {
    static const std::string kSolver = "bilevel_simplex_solver";
    std::vector<std::pair<std::string, std::string>> out;
    for (const FeatureControl& c : feature_controls())
      {
        bool solver_control = kSolver == c.name;
        const std::string needs(c.requires);
        for (std::size_t start = 0; !solver_control && start < needs.size();)
          {
            std::size_t end = needs.find(' ', start);
            if (end == std::string::npos) end = needs.size();
            const std::string need = needs.substr(start, end - start);
            solver_control = need.substr(0, need.find('=')) == kSolver;
            start = end + 1;
          }
        if (solver_control)
          out.emplace_back(c.name, feature_control_value(fields, c));
      }
    return out;
  }

  bool
  feature_control_value_allowed(const FeatureControl& control,
                                const std::string& value)
  {
    if (control.type != FeatureControlType::kString || !control.closed ||
        !control.known_values)
      return true;
    const std::vector<std::string> values = control.known_values();
    return std::find(values.begin(), values.end(), value) != values.end();
  }

  std::string
  feature_control_values_text(const FeatureControl& control)
  {
    if (!control.known_values) return "";
    const std::vector<std::string> values = control.known_values();
    std::string out;
    for (std::size_t i = 0; i < values.size(); ++i)
      out += std::string(i == 0 ? "" : i + 1 == values.size() ? " or " : ", ") +
             "\"" + values[i] + "\"";
    return out;
  }

  bool
  feature_controls_equal(const util::FeatureControlFields& a,
                         const util::FeatureControlFields& b)
  {
    for (const FeatureControl& c : feature_controls())
      if (feature_control_value(a, c) != feature_control_value(b, c))
        return false;
    return true;
  }
} // namespace beers
