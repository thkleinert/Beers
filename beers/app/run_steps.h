// -----------------------------------------------------------------------------
/// @file
/// @brief  The steps of the executable's main (RunBeers.cpp): the command
///         line (command_line.cpp) and the solve (solve_run.cpp), with the
///         settings the steps hand to each other, and the run that takes
///         them in order (run_main.cpp).
///
///         A step that can stop the run returns StepResult: the exit status
///         to return from main, or nothing to go on.  run_main runs the
///         steps in the order of their side effects; the order of the error
///         checks decides which error a user sees.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_APP_RUN_STEPS_H
#define BEERS_APP_RUN_STEPS_H 1

#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/core/status_codes.hpp>
#include <beers/lp_data/EnvironmentCheck.h>

namespace beers { namespace app {

// Process exit status.  The codes make the outcome of a run machine-readable
// without parsing the report: a benchmark harness tells a proven optimum
// from a wall-clock timeout, an infeasible model or a numerical failure.
//
// STABILITY CONTRACT: 0 stays "proven optimal" and 1 stays "the run did not
// produce a result" (usage error, unreadable instance, exception), which is
// what the shell reports for an aborted process anyway.  Scripts that only
// test `$? == 0` therefore keep working; a TIME LIMIT run reports 3.
//
// 0-4 and 7-11 are live.  5 and 6 exist only to keep the switch of
// exit_code_of exhaustive: run_native_bnb never assigns SUBOPTIMAL, and
// INPROGRESS is the constructor value, always overwritten before solve()
// returns.  Seeing either in a harness means that changed.
enum BeersExitCode : int {
  kExitOptimal    = 0,  // proven optimal
  kExitError      = 1,  // usage / unreadable instance / exception
  kExitInfeasible = 2,  // proven infeasible (a valid result, not a failure)
  kExitTimeLimit  = 3,  // time limit reached; incumbent may or may not exist
  kExitNumeric    = 4,  // numerical trouble / any other MIP exit code
  kExitSuboptimal = 5,  // (not currently produced) unproven incumbent
  kExitInProgress = 6,  // (not currently produced) solve() set no status
  kExitMemoryLimit = 7, // stopped by the memory limit; incumbent may or may not exist
  kExitSolutionLimit = 8, // stopped by a node, leaf, improving-solution or
                          // iteration limit; incumbent may or may not exist
  kExitObjectiveTarget = 9, // stopped on objective_target: incumbent at least
                            // as good as the target, bound valid
  kExitUnboundedRelaxation = 10, // the relaxation is unbounded; the bilevel
                                 // problem is not decided, bound -inf
  kExitUnbounded = 11 // the problem is proven unbounded (a model that solves
                      // as a plain LP); bound -inf, no incumbent
};

// The exit status to return from main, or nothing: the run goes on.
using StepResult = std::optional<int>;

// The settings of one run, as the command line and the preset leave them
// (and a test driver's settings, run_main).
struct RunSettings
{
  // The usage text for the program name argv[0].
  explicit RunSettings(const char* program);

  std::string usage_string;

  std::string instance_path = "";
  int         time_limit    = 3600;
  double      follower_unboundedness_time_limit = 1.0;
  double      memory_limit_gb = 0.0;  // 0 = no deterministic cap (live check only)
  std::string branching_policy;    // -b: a built-in branching policy
  int         threads = 1;         // >1 enables parallel heuristics + probing
  int         random_seed = 0;     // option random_seed of the KKT model (0 = default)
  // --preset <name>: a list of option settings from beers/app/presets.cpp.  An
  // explicit setting of the same option (-o, -C, --simplex, ...)
  // beats the preset's.
  std::string preset_name;
  // -o / --option name=value and --options-file, in command
  // line order; applied to the KKT model last, after the preset's settings.
  std::vector<std::pair<std::string, std::string>> highs_options;
  bool        verbose = false;
  // PADM root heuristic's stopping mode: 1=first feasible, 2=partial
  // minimum, 3=objective-cut improvement rounds (default); -P off is the
  // two options bilevel_padm_root=off and bilevel_padm_node=off, a mode is
  // both on.  (mode sweeps: docs/heuristics.md)
  int         padm_mode = 3;
  double      padm_penalty = 0.0;  // 0 = scale-aware default
  // Node-level PADM every K-th evaluated open node: 50 in the executable,
  // another K from a test driver (run_main).
  int         padm_node_freq = 50;
  core::RelaxationMode relaxation = core::RelaxationMode::LP_LP;
  std::string relaxation_arg;     // the last -r value
  bool        relaxation_given = false;  // -r appeared (`-r ""` is an error)
  // HiGHS presolve for the main KKT model; "off" is the
  // original-column-space debugging route (BEERS_COMPL_CUT_CHECK_SOL,
  // presolve A/B).
  std::string presolve = "choose";

  // The preset's banner text (its name and the options the command line
  // overrides) and its option settings, set by resolve_preset.
  std::string preset_banner;
  std::vector<std::pair<std::string, std::string>> preset_options;
};

// --- The command line (command_line.cpp).

// Prints the environment check's error lines; false when there are any.
bool environment_valid(const EnvironmentCheck& check);

// Starts the phase clock and the live terminal footer.
void start_run_log();

// The getopt loop: the options in command line order.  --help and
// --version print theirs and stop with 0, a malformed value stops with 1.
StepResult parse_arguments(int argc, char** argv, RunSettings& run);

// The relaxation of -r: lp-lp, or mip-lp where the switch allows it.
StepResult resolve_relaxation(RunSettings& run);

// The settings of --preset, in front of the command line's.
StepResult resolve_preset(RunSettings& run);

// An instance is named.
StepResult check_instance_given(const RunSettings& run);

// --- The solve (solve_run.cpp).

// The solver options of the run, and their usage check.
StepResult build_solver_options(const RunSettings& run,
                                core::Options& options);

// The configuration banner.
void print_banner(const core::Options& options, const RunSettings& run);

// The instance's title block and the parse.
core::KktReformulation load_model(const RunSettings& run);

// The instance's dimensions, closing its block.
void report_model(const core::KktReformulation& problem,
                  const RunSettings& run);

// The solve and its report; the solve's status.
core::StatusCode solve_model(core::KktReformulation& problem,
                             const core::Options& options);

// The exit status of a solve's status.
int exit_code_of(core::StatusCode status);

// The solve steps from the options to the exit status, with the run's
// exception handlers.
int run_solve(const RunSettings& run);

// --- The run (run_main.cpp).

// The steps above in order, from the environment check to the exit status
// to return from main.  test_settings, when set, changes the settings after
// the preset's (a test driver sets padm_node_freq there); the executable
// passes none.
int run_main(int argc, char** argv,
             const std::function<void(RunSettings&)>& test_settings = {});

}} // namespace beers::app

#endif // BEERS_APP_RUN_STEPS_H
