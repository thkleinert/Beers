// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The environment variables the solver no longer reads (see
///         RetiredEnvironment.h).
// -----------------------------------------------------------------------------

#include <beers/lp_data/RetiredEnvironment.h>
#include <beers/lp_data/FeatureControlTable.h>
#include <beers/util/env_flag.hpp>

#include <cstdlib>
#include <iterator>
#include <set>
#if defined(_WIN32)
#include <stdlib.h>       // _environ
#elif defined(__APPLE__)
#include <crt_externs.h>  // _NSGetEnviron(); macOS headers never declare environ
#else
#include <unistd.h>       // environ
#endif

namespace beers
{
  namespace
  {
    // Environment variables removed earlier without a replacement option:
    // their value is fixed in the code now.  They stay here so that a
    // script that still sets one stops instead of measuring the defaults.
    const char* const kRemovedEnvironment[] = {
      "HBS_EQ_DEFER", "HBS_COMPL_ROWDIRTY", "HBS_FBBT_INFMARK",
      "HBS_LAMBDA_CLEANUP_RANK", "HBS_FACE_CANON", "HBS_CUT_ANCHOR_MINSHIFT",
      "HBS_CUT_MINSCORE_LOW", "HBS_SD_ONEFACET_SHORTCUT",
      "HBS_SD_ROOT_AGG_ONLY_FAM", "HBS_GREEDY_COUPLING_GATES_COMPLETION",
      "HBS_GREEDY_CUMULATIVE_CLOCK", "HBS_GREEDY_DOMBOUND_SHIFT",
      "HBS_PADM_DUAL_BOUNDS", "HBS_HEUR_POOL_K", "HBS_HEUR_WALL_STOP",
      "HBS_ROOT_PRIMAL", "HBS_TREE_ASYNC", "HBS_PARALLEL_START_SECS",
      "HBS_PARALLEL_START_NODES", "HIGHS_COMPL_FBBT_BUDGET",
      "HBS_COMPL_PROBE_PAIRSAFE", "HBS_COMPL_PROBE_MAXFRUITLESS",
      "HIGHS_COMPL_PROBE_TIME", "HIGHS_COMPL_PROBE_MIN_FOLLOWUP",
      "HIGHS_COMPL_PROBE_STALL_FRAC", "HIGHS_COMPL_PROBE_STALL_MIN",
      "HIGHS_COMPL_PROBE_STALL_MAX", "HBS_PROBE_TAIL_MIN", "HBS_PROBE_CAPOUT",
      "HBS_PROBE_ITERLIMIT", "HBS_PROBE_PROPSWEEP", "HBS_PROBE_PROPSWEEP_WORK",
      "HIGHS_COMPL_PROP_DYN",
      "HBS_USERSOL_REPAIR_ITERS", "HBS_CUT_ROOT_LIMIT",
      "HBS_SEP_BOUND_STALL_K", "HIGHS_COMPL_DYN", "HIGHS_COMPL_TILT",
      "HIGHS_COMPL_TILT_L", "HBS_CUT_TILT_BESTOF", "HBS_CUT_MINSCORE",
      "HBS_CUT_MINSCORE_DEPTH", "HBS_CUT_MINSCORE_F0", "HIGHS_COMPL_CAND_MULT",
      "HIGHS_COMPL_PAR", "HIGHS_COMPL_GLOBALIZE_MINREL",
      "HIGHS_COMPL_GLOBALIZE_MAXDEAD", "HBS_SD_ONEFACET_MIN_NNZ",
      "HBS_R_COMPL_OES", "HBS_SD_VACUOUS_SEED",
      "HBS_GREEDY_COUPLING_MAX", "HBS_GREEDY_FOLL_PRESOLVE", "HBS_FC_HPR_SEED",
      "HBS_ROUND_SECS", "HBS_ROUND_TRIES", "HBS_PADM_SEED",
      "HBS_PADM_LANES_MAX_NNZ", "HBS_PADM_PROBE_MAX", "HBS_PADM_NOPOINT_CAP",
      "HBS_DVS_EARLY_NOPOINT", "HBS_DVS_DRY", "HBS_DVS_SEEDED_DRY",
      "HBS_DVS_ROOTLP_DRY_MIN", "HBS_DVS_NOPOINT_TIME", "HBS_DVS_MAX_NNZ",
      "HBS_CLNS_NODES", "HBS_CLNS_TIME", "HBS_CLNS_LADDER",
      "HBS_REPAIR_PERSIST", "HBS_HEUR_SKIP_GAP", "HBS_HEUR_WALL_CLAMP",
      "HBS_NODE_HEUR_POOL_FRAC", "HBS_PAIR_RESTART_GAPFRAC",
      "HBS_PAIR_RESTART_MAX", "HBS_PAIR_RESTART_TREEWT",
      "HBS_ROOT_RACE_LANES", "HBS_ROOT_RACE_GRACE", "HBS_ROOT_RACE_MAX_NNZ",
      "HBS_TREE_ASYNC_MIN_OPEN", "HBS_TREE_ASYNC_HEARTBEAT", "HBS_PLUNGE",
      "HBS_TREE_WORKERS",
      // The node-LP engine's kernel, lane and probe-route settings.
      "HBS_PIN_CACHE_ENTRIES", "HBS_PIN_CLEANUP_CAP",
      "HBS_PIN_CLEANUP_CAP_MIN", "HBS_PIN_CLEANUP_PERTURB_ROWS",
      "HBS_PIN_CUTOFF_BACKOFF", "HBS_PIN_CUTOFF_MARGIN",
      "HBS_PIN_CUTOFF_SCREEN_EVERY", "HBS_PIN_DENSE_RATIO",
      "HBS_PIN_ELIG_DIFF", "HBS_PIN_ETA_SHARE", "HBS_PIN_FRESH_OBJ_ERROR",
      "HBS_PIN_FT_LARGE", "HBS_PIN_FT_MULT", "HBS_PIN_MAX_UPDATES",
      "HBS_PIN_NOISE_REFINES", "HBS_PIN_PERTURB", "HBS_PIN_PERTURB_FREE_MIN",
      "HBS_PIN_PERTURB_FREE_SHARE", "HBS_PIN_PHASE1_FREE_BOUND",
      "HBS_PIN_PHASE1_FREE_BOX", "HBS_PIN_PHASE1_LARGE_ROWS",
      "HBS_PIN_POLISH", "HBS_PIN_PRIMAL_PERTURB",
      "HBS_PIN_PROBE_CHAIN_CAPPED_ROWS", "HBS_PIN_PROBE_COPIES",
      "HBS_PIN_PROBE_NATIVE_NNZ", "HBS_PIN_PROBE_NATIVE_ROWS",
      "HBS_PIN_PROBE_REBASE_CAP", "HBS_PIN_PROBE_ROUTE", "HBS_PIN_RAY_EXEMPT",
      "HBS_PIN_REFACTOR_EXTEND_MAX", "HBS_PIN_REFACTOR_EXTEND_MIN",
      "HBS_PIN_ROWWISE_DUALS", "HBS_PIN_SCALE_DENSE",
      "HBS_PIN_SCALE_DENSE_MAXSHARE", "HBS_PIN_SCALE_DENSE_MIN",
      "HBS_PIN_SCALE_DENSE_MINNZ", "HBS_PIN_SCALE_DENSE_ROWMAX",
      "HBS_PIN_SEPA_ROUTE", "HBS_PIN_SHIFT_MARGIN_SCALE", "HBS_PIN_TIE_AFTER",
      "HBS_PIN_TIE_BREAK", "HBS_PIN_TIE_BREAK_LARGE",
      "HBS_PIN_TIE_PERTURBED_MININF", "HBS_PIN_TIE_PINNED",
      "HBS_PIN_TIE_PINNED_MAX_FREE", "HBS_PIN_TIE_PINNED_ROWS",
      "HBS_PIN_TIE_SCALE", "HBS_PIN_TIE_SCALE_LARGE", "HBS_PIN_UNBOXED_TOL",
      "HBS_PIN_UNBOXED_TOL_LARGE", "HBS_PROBE_CAPOUT_MISSRUN",
      "HBS_PROBE_VALUE_GATE",
      // The sample parameters of the probe route's removed wall-rate
      // guard: the engine answers every probe LP.
      "BEERS_LP_PROBE_GUARD_RATIO", "BEERS_LP_PROBE_GUARD_ITERS",
      "BEERS_LP_PROBE_GUARD_FLOOR_US",
      // The budgeted arm of the root candidate polish: the polish runs
      // outside the root-heuristic budget.
      "BEERS_HEUR_ROUND_BUDGETED",
      // The window and the threshold of the cut-usefulness detector.
      "BEERS_CUTUSE_WINDOW", "BEERS_CUTUSE_MINFRAC",
      // The simplex choice of PADM's warm re-solves: they run the primal
      // simplex.
      "BEERS_PADM_DUAL_RESOLVE",
      // A fixed byte bound of the node route's checkpoint cache: the bound
      // scales with the largest entry.
      "BEERS_LP_CACHE_MB",
      // The row bound of the engine's entry perturbation: a constant of the
      // engine (Config::perturbMaxRows).
      "BEERS_LP_PERTURB_MAX_ROWS",
      // The pool draw of the root completion: the completion is bounded by
      // the wall deadline and the effort left.
      "BEERS_HEUR_COMPLETION_UNCAPPED",
      // The root pool's fraction of the time limit and the node
      // heuristics' warm-up: the heuristic ledger (#461) sizes every
      // engine's effort from the solve's work.
      "BEERS_HEUR_POOL_FRAC", "BEERS_NODE_HEUR_START",
      // The node query frequency under its environment names: the solver
      // sets it on the KKT model (node PADM, the registered node
      // heuristics), and code that drives a solver object sets it through
      // Highs::setMipNodeQueryFrequency; it is not an environment setting.
      "BEERS_USERSOL_NODE_FREQ", "HIGHS_USERSOL_NODE_FREQ",
      // The face LP's iteration limit: a constant of the face strategy,
      // passed through ComplBranchPointLp::faceOptimum.
      "BEERS_FACE_CANON_ITERS",
      // The node-PADM frequency: the option bilevel_padm_node_frequency.
      "BEERS_TEST_PADM_NODE_FREQ",
      // The verbosity of a library solve: the option bilevel_verbose.
      "BEERS_VERBOSE",
    };

    // What the retired-variable error adds for a variable whose value meant
    // more than on/off: where that part of the value is set now.
    const char*
    retired_hint(const std::string& name)
    {
      if (name == "HBS_PADM")
        return "; PADM always runs the objective-cut improvement rounds, "
               "and -P off switches root and node PADM off";
      if (name == "HBS_PADM_NODE")
        return "; on runs node PADM at every 50th evaluated open node, and "
               "the option bilevel_padm_node_frequency sets another "
               "frequency";
      return "";
    }
  } // namespace

  std::string
  renamed_environment_name(const std::string& name)
  {
    // The solver's environment variables were HBS_*, the MIP layer's own
    // ones HIGHS_COMPL_* (HIGHS_USERSOL_NODE_FREQ is a removed name, see
    // removed_environment_names), and PADM's two
    // PADM_DUAL_RESOLVE and PADM_SOLVER_LOG, until Beers; they are BEERS_*
    // now (PADM's keep their PADM_ after the new prefix).  The node-LP
    // engine's HBS_PIN_* ones are BEERS_LP_*.
    if (name.rfind("HBS_PIN_", 0) == 0) return "BEERS_LP_" + name.substr(8);
    if (name.rfind("HBS_", 0) == 0) return "BEERS_" + name.substr(4);
    if (name.rfind("HIGHS_COMPL_", 0) == 0)
      return "BEERS_" + name.substr(6);
    if (name == "PADM_DUAL_RESOLVE" || name == "PADM_SOLVER_LOG")
      return "BEERS_" + name;
    return "";
  }

  std::string
  retired_environment_error()
  {
    std::set<std::string> reported;
    return retired_environment_error(reported);
  }

  std::string
  retired_environment_error(std::set<std::string>& reported)
  {
    std::string msg;
    for (const FeatureControl& c : feature_controls())
      {
        // `replaces` lists environment names and flags; only the former
        // can be set in the environment.
        const std::string list(c.replaces);
        std::size_t start = 0;
        while (start < list.size())
          {
            std::size_t end = list.find(' ', start);
            if (end == std::string::npos) end = list.size();
            const std::string name = list.substr(start, end - start);
            start = end + 1;
            if (name.empty() || name[0] == '-') continue;
            if (::beers::util::beers_env_value(name.c_str()) &&
                reported.insert(name).second)
              msg += "Error: the environment variable " + name +
                     " is no longer read; use the solver option " + c.name +
                     " instead (-o " + c.name + "=<value>)" +
                     retired_hint(name) + ".\n";
          }
      }
    for (const std::string& name : removed_environment_names())
      if (::beers::util::beers_env_value(name.c_str()) &&
          reported.insert(name).second)
        {
          if (name == "BEERS_USERSOL_NODE_FREQ" ||
              name == "HIGHS_USERSOL_NODE_FREQ")
            msg += "Error: the environment variable " + name +
                   " is not a setting: the solver sets the node cadence of "
                   "its heuristics itself (node PADM, the registered node "
                   "heuristics), and code that drives a solver object sets "
                   "it with Highs::setMipNodeQueryFrequency; unset it.\n";
          else if (name == "BEERS_TEST_PADM_NODE_FREQ")
            msg += "Error: the environment variable " + name +
                   " was removed; use the solver option "
                   "bilevel_padm_node_frequency instead (-o "
                   "bilevel_padm_node_frequency=<value>).\n";
          else if (name == "BEERS_VERBOSE")
            msg += "Error: the environment variable " + name +
                   " was removed; use the solver option bilevel_verbose "
                   "instead (-o bilevel_verbose=on, or -V).\n";
          else
            msg += "Error: the environment variable " + name +
                   " was removed and its value is fixed in the code; unset "
                   "it.\n";
        }
    // Any other name under an old prefix: the solver reads it only under
    // its new spelling.
#if defined(_WIN32)
    char** env = _environ;
#elif defined(__APPLE__)
    char** env = *_NSGetEnviron();
#else
    char** env = environ;
#endif
    std::set<std::string> renamed;
    for (; env && *env; ++env)
      {
        const std::string kv(*env);
        const std::string name = kv.substr(0, kv.find('='));
        const std::string now = renamed_environment_name(name);
        if (!now.empty() && !reported.count(name)) renamed.insert(name);
      }
    reported.insert(renamed.begin(), renamed.end());
    for (const std::string& name : renamed)
      msg += "Error: the environment variable " + name +
             " is no longer read: environment variables now use the prefix "
             "BEERS_; " + name + " would be " +
             renamed_environment_name(name) + ".\n";
    return msg;
  }

  std::string
  optionSettingError(const std::string& name, const std::string& value)
  {
    // The options Beers added under the mip_ prefix carry the bilevel_
    // prefix; the mip_ spelling names its bilevel_ one.
    static const char* const kBilevelPrefixed[] = {
        "complementarity_branching_policy",
        "complementarity_branching_point",
        "complementarity_cut_limit", "complementarity_cut_frequency",
        "best_bound_node_interval", "max_tree_memory",
        "min_free_memory"};
    for (const char* rest : kBilevelPrefixed)
      if (name == std::string("mip_") + rest)
        return "Error: option: " + name + " was removed; use bilevel_" +
               rest + ".\n";
    // It only selected one of the four built-in policies by number.
    if (name == "mip_complementarity_branching_rule")
      return "Error: option: mip_complementarity_branching_rule was "
             "removed; use bilevel_complementarity_branching_policy="
             "max-product | pseudocost | probe | maxminviolation "
             "(rules 0 to 3), or -b.\n";
    return "Error: option: unknown option name or invalid value in '" +
           name + "=" + value + "'.\n";
  }

  const std::vector<std::string>&
  removed_environment_names()
  {
    static const std::vector<std::string> kNames(
        std::begin(kRemovedEnvironment), std::end(kRemovedEnvironment));
    return kNames;
  }
} // namespace beers
