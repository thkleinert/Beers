// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The command line steps of the executable's main (run_steps.h):
///         the environment check's report, the options, the relaxation, the
///         preset and the instance argument.
// -----------------------------------------------------------------------------

#include <fstream>
#include <iostream>
#include <getopt.h>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <climits>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include <beers/lp_data/FeatureControlTable.h>
#include <beers/util/log_layout.hpp>

#include "util/ClassicLocale.h"

#include "presets.h"
#include "run_steps.h"
#include "TerminalFooter.h"

namespace beers { namespace app {

namespace {

// getopt_long values for the long-only options (no short letter): any
// value outside the char range works; these just have to be distinct from
// every character in short_opts_ext.
enum BeersLongOpt : int {
  kOptSeed         = 1002,  // --seed <n>
  kOptHighsOption  = 1003,  // --highs-option: removed, a usage error naming -o
  kOptSerialTree   = 1004,  // --serial-tree (force serial tree at j >= 2)
  kOptPreset       = 1005,  // --preset <name> (beers/app/presets.cpp)
  kOptNoBuiltinRootHeur = 1006, // --no-builtin-root-heur
  kOptCheckFollowerUnboundedness = 1007,
  kOptFollowerUnboundednessTimeLimit = 1008,
  kOptNoCheckFollowerUnboundedness = 1009,
  kOptMemoryLimit  = 1011,  // --memory-limit <GB>
  kOptOptionsFile  = 1012,  // --options-file <path>
  kOptVersion      = 1013,  // --version
  kOptSimplex      = 1014,  // --simplex <beers-lp|highs>
  kOptParallelTree = 1015   // --parallel-tree (parallel tree on every model)
};

} // namespace

RunSettings::RunSettings(const char* program)
  : usage_string("\nUsage: " + std::string(program)
    + " -i <instance> [options]\n"
      "\n  -i, --instance <path>     instance to solve (required)\n"
      "  -t, --time-limit <secs>   wall-clock limit of the whole run (default\n"
      "                            3600; -o time_limit=<secs> wins over it)\n"
      "      --memory-limit <GB>   deterministic cap on the open-node storage\n"
      "                            estimate (default: none; -o\n"
      "                            bilevel_max_tree_memory=<MB>, which it\n"
      "                            overrides). Independent of this,\n"
      "                            the solve stops when the memory still available\n"
      "                            to the process runs low (-o\n"
      "                            bilevel_min_free_memory=<MB>; 0 turns it off)\n"
      "  -b, --branching-rule <r>  max-product (default) | pseudocost | probe |\n"
      "                            maxminviolation (-o\n"
      "                            bilevel_complementarity_branching_policy)\n"
      "  -j, --threads <n>         thread count (default 1). At -j >= 2 the\n"
      "                            run is not deterministic; tick budgets remain the default.\n"
      "                            Root probe and tree are parallel BY DEFAULT.\n"
      "      --serial-tree         force the tree SERIAL even at -j >= 2\n"
      "                            (-o bilevel_parallel_tree=off)\n"
      "      --parallel-tree       the parallel tree at -j >= 2, the default\n"
      "                            (-o bilevel_parallel_tree=on)\n"
      "      --seed <n>            random seed of the solve (option random_seed,\n"
      "                            default 0)\n"
      "      --simplex <s>         beers-lp (default) | highs: the simplex solver;\n"
      "                            beers-lp: the Beers LP engine answers every\n"
      "                            simplex solve; highs: every LP goes to the\n"
      "                            HiGHS simplex\n"
      "                            (-o bilevel_simplex_solver=beers-lp | highs)\n"
      "  -o, --option k=v          solver option: a feature control, a Beers\n"
      "                            setting with a value or a built-in solver\n"
      "                            option (beers/docs/solver_options.md lists\n"
      "                            them all); repeatable, the last setting of\n"
      "                            a name wins\n"
      "      --options-file <path> option settings, one 'name = value' per line\n"
      "                            ('#' starts a comment line, after any\n"
      "                            indentation), read in place\n"
      "  -C, --cut-mode <mode>     none | root (default) | node | both\n"
      "      --preset <name>       named configuration (beers/app/presets.cpp); an\n"
      "                            explicit setting of an option overrides it\n"
      "  -P, --padm <mode>         off | improve (default). off = no PADM:\n"
      "                            root and node PADM off (-o\n"
      "                            bilevel_padm_root=off and\n"
      "                            bilevel_padm_node=off); improve = both on\n"
      "      --no-builtin-root-heur  switch the built-in bilevel ROOT\n"
      "                            heuristics off (node PADM, the MIP heuristics\n"
      "                            and user heuristics still run)\n"
      "  -p, --presolve <mode>     on | off | choose (default). off = the\n"
      "                            original-column-space debug route\n"
      "      --check-follower-unboundedness\n"
      "                            follower presolve recession LP (default on;\n"
      "                            -o bilevel_follower_unboundedness_check=on)\n"
      "      --no-check-follower-unboundedness\n"
      "                            disable it (...=off)\n"
      "      --follower-unboundedness-time-limit <secs>\n"
      "                            whole-check cap (default 1; 0 = no budget;\n"
      "                            -o bilevel_follower_unboundedness_time_limit)\n"
      "  -V, --verbose             verbose log (default off; shorthand for\n"
      "                            -o bilevel_verbose=on)\n"
      "  -h, --help                this message\n"
      "      --version             print the version and exit\n"
      "\n  The root-aggregated SD block is on by default\n"
      "  (-o bilevel_sd_root_block=off switches it off).\n"
      "\nExit status: 0 optimal, 1 error (usage/instance/exception),\n"
      "  2 infeasible, 3 time limit, 4 numerical trouble or another solve\n"
      "  error, 7 memory limit, 8 node, solution or iteration limit,\n"
      "  9 objective target reached, 10 unbounded relaxation (the bilevel\n"
      "  problem is not decided), 11 unbounded (a model that solves as a\n"
      "  plain LP, proven unbounded).\n")
{
}

bool
environment_valid(const EnvironmentCheck& check)
{
  // The environment is checked before anything else: a retired variable,
  // a value its kind does not accept and an unknown BEERS_* name stop the
  // run (environment_error, beers/lp_data/EnvironmentCheck.h).
  if (!check.error().empty())
    {
      std::cerr << check.error();
      return false;
    }
  return true;
}

void
start_run_log()
{
  // Anchors the phase clock (log_layout.hpp): every block's close line
  // reports elapsed since here.
  beers::util::log_clock_start();
  // The executable's run log is stdout, whatever log options of the solver
  // object a run passes (-o log_file, log_to_console, output_flag direct the
  // solver object's log only), so the run log does not follow that log.
  beers::util::set_log_stream(&std::cout);
  // The live terminal footer draws the run's progress from the first block
  // title on (an interactive terminal only, never under -V).
  beers::app::install_terminal_footer();
}

StepResult
parse_arguments(int argc, char** argv, RunSettings& run)
{
  const option long_opts[] = {
    { "instance",             required_argument, nullptr, 'i' },
    { "time-limit",           required_argument, nullptr, 't' },
    { "relaxation",           required_argument, nullptr, 'r' },
    { "branching-rule",       required_argument, nullptr, 'b' },
    { "threads",              required_argument, nullptr, 'j' },
    { "verbose",              no_argument,       nullptr, 'V' },
    { "cut-mode",             required_argument, nullptr, 'C' },
    { "padm",                 required_argument, nullptr, 'P' },
    { "padm-penalty",         required_argument, nullptr, 'Q' },
    { "presolve",             required_argument, nullptr, 'p' },
    // long-only options (no short letter): values above the char range
    { "serial-tree",          no_argument,       nullptr, kOptSerialTree },
    { "parallel-tree",        no_argument,       nullptr, kOptParallelTree },
    { "seed",                 required_argument, nullptr, kOptSeed },
    { "option",               required_argument, nullptr, 'o' },
    { "highs-option",         optional_argument, nullptr, kOptHighsOption },
    { "simplex",              required_argument, nullptr, kOptSimplex },
    { "options-file",         required_argument, nullptr, kOptOptionsFile },
    { "preset",               required_argument, nullptr, kOptPreset },
    { "no-builtin-root-heur", no_argument,       nullptr, kOptNoBuiltinRootHeur },
    { "check-follower-unboundedness", no_argument, nullptr, kOptCheckFollowerUnboundedness },
    { "no-check-follower-unboundedness", no_argument, nullptr, kOptNoCheckFollowerUnboundedness },
    { "follower-unboundedness-time-limit", required_argument, nullptr, kOptFollowerUnboundednessTimeLimit },
    { "memory-limit",         required_argument, nullptr, kOptMemoryLimit },
    { "help",                 no_argument,       nullptr, 'h' },
    { "version",              no_argument,       nullptr, kOptVersion },
    { nullptr, no_argument, nullptr, 0 }
  };
  // The root-aggregated SD block has no flag (the option
  // bilevel_sd_root_block switches it; bilevel_sd_exact_row pre-empts it);
  // -R and -X are not short options and are rejected with "invalid option".
  // Lowercase `-r` (relaxation mode, e.g. `-r lp-lp`) is unrelated.
  const char* const short_opts_ext = "i:t:r:b:j:VC:P:Q:p:o:h";

  const std::string& usage_string = run.usage_string;
  auto& highs_options = run.highs_options;

  // an integer: the whole text an optional sign and decimal digits, in the
  // range of int (util/ClassicLocale.h)
  auto parse_int = [&usage_string](const char* s, const char* what) {
    long long v = 0;
    if (!classicStrictInteger(s, std::strlen(s), v) || v < INT_MIN ||
        v > INT_MAX)
      {
        std::cerr << "Invalid " << what << ": '" << s << "'\n"
                  << usage_string << std::endl;
        std::exit(1);
      }
    return (int)v;
  };
  // a double: the whole text a decimal number, inf or infinity
  // (util/ClassicLocale.h); the flag checks its range
  auto parse_double = [&usage_string](const char* s, const char* what) {
    double v = 0;
    if (!classicStrictNumber(s, std::strlen(s), kClassicNumberInfinity, v))
      {
        std::cerr << "Invalid " << what << ": '" << s << "'\n"
                  << usage_string << std::endl;
        std::exit(1);
      }
    return v;
  };

  // -C is the shorthand for the two cut options (default root on, node
  // off).
  auto set_cut_mode = [&](const std::string& m) {
    const char* root = nullptr;
    const char* node = nullptr;
    if (m == "none")       { root = "off"; node = "off"; }
    else if (m == "root")  { root = "on";  node = "off"; }
    else if (m == "node")  { root = "off"; node = "on"; }
    else if (m == "both")  { root = "on";  node = "on"; }
    if (!root)
      {
        std::cerr << "Warning: unknown -C value '" << m
                  << "', keeping defaults\n";
        return;
      }
    highs_options.emplace_back("bilevel_compl_root_cuts", root);
    highs_options.emplace_back("bilevel_compl_node_cuts", node);
  };

  while (true)
    {
      const auto opt = getopt_long(argc, argv, short_opts_ext, long_opts, nullptr);
      if (opt == -1) break;

      switch (opt)
        {
        case 'i': run.instance_path = optarg;  break;
        case 't':
          run.time_limit = parse_int(optarg, "time limit (-t)");
          if (run.time_limit < 0)
            {
              std::cerr << "Invalid time limit (-t): '" << optarg
                        << "' (at least 0)\n" << usage_string << std::endl;
              return kExitError;
            }
          break;
        case kOptCheckFollowerUnboundedness:
          highs_options.emplace_back("bilevel_follower_unboundedness_check", "on");
          break;
        case kOptNoCheckFollowerUnboundedness:
          highs_options.emplace_back("bilevel_follower_unboundedness_check", "off");
          break;
        case kOptFollowerUnboundednessTimeLimit:
          run.follower_unboundedness_time_limit = parse_double(
              optarg, "follower-unboundedness time limit");
          if (!std::isfinite(run.follower_unboundedness_time_limit) ||
              run.follower_unboundedness_time_limit < 0)
            {
              std::cerr << "Follower-unboundedness time limit must be finite and nonnegative\n";
              return kExitError;
            }
          break;
        case 'j': run.threads       = std::max(1, parse_int(optarg, "thread count (-j)")); break;
        case kOptSerialTree:
          highs_options.emplace_back("bilevel_parallel_tree", "off");
          break;
        case kOptParallelTree:
          highs_options.emplace_back("bilevel_parallel_tree", "on");
          break;
        case kOptMemoryLimit:
          run.memory_limit_gb = parse_double(optarg, "memory limit in GB (--memory-limit)");
          if (!(run.memory_limit_gb >= 0.0)) { std::cerr << "--memory-limit must be >= 0\n" << usage_string << std::endl; return kExitError; }
          break;
        case kOptSeed:
          run.random_seed = parse_int(optarg, "random seed (--seed)");
          if (run.random_seed < 0)
            {
              std::cerr << "Invalid random seed (--seed): '" << optarg
                        << "' (at least 0)\n" << usage_string << std::endl;
              return kExitError;
            }
          break;
        case kOptSimplex:
          {
            // Shorthand for the option bilevel_simplex_solver, appended to
            // the option list in place.
            const beers::FeatureControl* control =
                beers::find_feature_control("bilevel_simplex_solver");
            if (!beers::feature_control_value_allowed(*control, optarg))
              {
                std::cerr << "Invalid --simplex '" << optarg
                          << "': expected beers-lp or highs\n" << usage_string
                          << std::endl;
                return kExitError;
              }
            highs_options.emplace_back("bilevel_simplex_solver", optarg);
          }
          break;
        case kOptHighsOption:
          std::cerr << "Error: --highs-option was removed; use -o.\n";
          return kExitError;
        case 'o':
          {
            const std::string kv(optarg);
            const auto eq = kv.find('=');
            if (eq == std::string::npos || eq == 0 || eq + 1 == kv.size())
              {
                std::cerr << "Invalid -o / --option '" << kv
                          << "': expected name=value\n" << usage_string
                          << std::endl;
                return kExitError;
              }
            highs_options.emplace_back(kv.substr(0, eq), kv.substr(eq + 1));
          }
          break;
        case kOptOptionsFile:
          {
            // The options-file format of HiGHS: one
            // `name = value` per line; blank lines and comment lines (the
            // first character other than a space or tab is '#') are
            // skipped.  The settings take the file's place in the command
            // line order.
            std::ifstream in(optarg);
            if (!in)
              {
                std::cerr << "Cannot read the options file '" << optarg
                          << "'\n";
                return kExitError;
              }
            const std::string blank = "\t\n\v\f\r\"\' ";
            auto trim = [&blank](const std::string& t) {
              const auto b = t.find_first_not_of(blank);
              if (b == std::string::npos) return std::string();
              return t.substr(b, t.find_last_not_of(blank) - b + 1);
            };
            std::string line;
            int line_no = 0;
            while (std::getline(in, line))
              {
                ++line_no;
                const auto first = line.find_first_not_of(" \t\r");
                if (first == std::string::npos || line[first] == '#')
                  continue;
                const auto eq = line.find('=');
                const std::string name =
                    eq == std::string::npos ? "" : trim(line.substr(0, eq));
                const std::string value =
                    eq == std::string::npos ? "" : trim(line.substr(eq + 1));
                if (name.empty() || value.empty())
                  {
                    std::cerr << "Invalid line " << line_no
                              << " of the options file '" << optarg
                              << "': expected name = value\n";
                    return kExitError;
                  }
                highs_options.emplace_back(name, value);
              }
          }
          break;
        case 'b':
          {
            // The built-in policies of bilevel_complementarity_branching_policy.
            std::string b(optarg);
            if (b == "pseudocost" || b == "maxminviolation"
                || b == "probe")  // probe: probe-seeded pseudocost
              run.branching_policy = b;
            else
              {
                if (b != "max-product" && b != "default")
                  std::cerr << "Warning: unknown -b value '" << b
                            << "', using max-product\n";
                run.branching_policy = "max-product";
              }
          }
          break;
        case 'r':
          // Checked after the loop, so that --help still wins.
          run.relaxation_arg = optarg;
          run.relaxation_given = true;
          break;
        case 'V':
          // Shorthand for the option, appended in place: a later
          // -o bilevel_verbose=off wins.
          highs_options.emplace_back("bilevel_verbose", "on", /*dedicated=*/true);
          break;
        case 'C':
          set_cut_mode(optarg);
          break;
        case kOptPreset: run.preset_name = optarg; break;
        case kOptNoBuiltinRootHeur:
          highs_options.emplace_back("bilevel_root_heuristics", "off");
          break;
        case 'P':
          // -P sets both PADM switches, appended in place like any option
          // setting, so the last -P wins and a later -o still wins over
          // it: off is root and node PADM off, improve is both on.  Any
          // other value is a usage error.
          if (std::string(optarg) == "off")
            {
              highs_options.emplace_back("bilevel_padm_root", "off");
              highs_options.emplace_back("bilevel_padm_node", "off");
            }
          else if (std::string(optarg) == "improve")
            {
              highs_options.emplace_back("bilevel_padm_root", "on");
              highs_options.emplace_back("bilevel_padm_node", "on");
            }
          else if (std::string(optarg) == "first"
                   || std::string(optarg) == "stationary")
            {
              std::cerr << "Error: -P (--padm) " << optarg << " was removed; "
                           "PADM always runs the objective-cut improvement "
                           "rounds (-P improve).\n";
              return kExitError;
            }
          else
            {
              std::cerr << "Invalid -P '" << optarg
                        << "': expected off or improve\n" << usage_string
                        << std::endl;
              return kExitError;
            }
          break;
        case 'Q':
          std::cerr << "Error: -Q (--padm-penalty) was removed; the PADM "
                       "opening penalty is automatic.\n";
          return kExitError;
        case 'p':
          run.presolve = optarg;
          if (run.presolve != "on" && run.presolve != "off" && run.presolve != "choose")
            {
              std::cerr << "Invalid presolve mode (-p): '" << run.presolve
                        << "' (expected on|off|choose)\n"
                        << usage_string << std::endl;
              return kExitError;
            }
          break;
        case 'h':
          std::cout << usage_string << std::endl;
          return 0;  // asking for help is not an error
        case kOptVersion:
          std::cout << core::Solver::algorithm_info() << std::endl;
          return 0;
        case '?':
        default:
          std::cout << usage_string << std::endl;
          return kExitError;
        }
    }
  return std::nullopt;
}

StepResult
resolve_relaxation(RunSettings& run)
{
  // -r is not in the help: lp-lp is the only relaxation users choose.  An
  // explicit `-r lp-lp` (the evaluation harness passes it) is accepted;
  // mip-lp needs the internal switch (KktReformulation::mip_lp_allowed,
  // BEERS_ALLOW_MIP_LP); any other value is an error.
  if (run.relaxation_arg == "mip-lp")
    {
      const std::string refusal =
          core::KktReformulation::relaxation_refusal(core::RelaxationMode::MIP_LP);
      if (!refusal.empty())
        {
          std::cerr << "Error: -r mip-lp: " << refusal << "\n";
          return kExitError;
        }
      run.relaxation = core::RelaxationMode::MIP_LP;
    }
  else if (run.relaxation_given && run.relaxation_arg != "lp-lp")
    {
      std::cerr << "Invalid relaxation mode (-r): '" << run.relaxation_arg
                << "' (lp-lp is the only relaxation)\n";
      return kExitError;
    }
  return std::nullopt;
}

StepResult
resolve_preset(RunSettings& run)
{
  if (!run.preset_name.empty())
    {
      const beers::app::Preset* preset =
          beers::app::find_preset(run.preset_name);
      if (!preset)
        {
          std::cerr << "Unknown preset '" << run.preset_name << "'; known:";
          for (const auto& p : beers::app::presets())
            std::cerr << " " << p.name;
          std::cerr << "\n" << run.usage_string << std::endl;
          return kExitError;
        }
      run.preset_banner = run.preset_name;
      std::vector<std::string> overridden;
      // Preserve the full preset baseline for reporting. Its settings go
      // before the command line's, so the last explicit setting still wins.
      for (const auto& o : preset->options)
        {
          bool set_explicitly = false;
          for (const auto& kv : run.highs_options)
            set_explicitly = set_explicitly || kv.first == o.name;
          if (set_explicitly)
            overridden.push_back(o.name);
          run.preset_options.emplace_back(o.name, o.value);
        }
      if (!overridden.empty())
        {
          run.preset_banner += " (overridden:";
          for (const auto& n : overridden) run.preset_banner += " " + n;
          run.preset_banner += ")";
        }
    }
  return std::nullopt;
}

StepResult
check_instance_given(const RunSettings& run)
{
  if (run.instance_path.empty())
    {
      std::cout << "No instance specified.\n" << run.usage_string << std::endl;
      return kExitError;
    }
  return std::nullopt;
}

}} // namespace beers::app
