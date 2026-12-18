// -----------------------------------------------------------------------------
/// @file
/// @brief  The executable `beers`: the LP-LP bilevel solver on an instance
///         file, through the KKT reformulation and the native
///         complementarity branch-and-bound (no big-M).
///
///         main runs the steps of run_steps.h in order: the environment
///         check, the command line, the relaxation, the preset, the test
///         hooks, the instance argument and the solve.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <iostream>

#include <beers/util/env_flag.hpp>
#include <beers/lp_data/EnvironmentCheck.h>

#include "run_steps.h"

int
main(int argc, char** argv)
{
  using namespace beers::app;

  // The check is held for the whole run: the environment counts as
  // validated while it is alive (beers/lp_data/EnvironmentCheck.h).
  const beers::EnvironmentCheck env_check;
  if (!environment_valid(env_check))
    return kExitError;

  RunSettings run(argv[0]);
  start_run_log();
  if (const StepResult stop = parse_arguments(argc, argv, run))
    return *stop;
  if (const StepResult stop = resolve_relaxation(run))
    return *stop;

  // The log starts with a blank line (after the options, so that --version
  // and --help print theirs alone).
  std::cout << "\n";

  // --preset: its option settings, in front of the command line's.
  if (const StepResult stop = resolve_preset(run))
    return *stop;
  read_test_hooks(run);

  // -V decides the run's verbosity, from the configuration banner before the
  // instance load to the end of the solve; BEERS_VERBOSE in the environment
  // does not count for the executable.
  const beers::util::VerboseScope verbose_scope(run.verbose);
  // The parallel tree (option bilevel_parallel_tree, on by default) runs
  // at -j >= 2; --serial-tree switches it off.  It parallelises the TREE.
  // The parallel root probe and the
  // root LP race are on at -j >= 2.  The root heuristic chain is the same
  // at every thread count.

  if (const StepResult stop = check_instance_given(run))
    return *stop;
  return run_solve(run);
}
