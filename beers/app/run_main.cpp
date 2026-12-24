// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The run of the executable `beers` (run_steps.h): the steps of
///         command_line.cpp and solve_run.cpp in order, from the
///         environment check to the solve's exit status.
// -----------------------------------------------------------------------------

#include <iostream>

#include <beers/lp_data/EnvironmentCheck.h>

#include "run_steps.h"

namespace beers { namespace app {

int
run_main(int argc, char** argv)
{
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

  // The parallel tree (option bilevel_parallel_tree, on by default) runs
  // at -j >= 2; --serial-tree switches it off.  It parallelises the TREE.
  // The parallel root probe and the
  // root LP race are on at -j >= 2.  The root heuristic chain is the same
  // at every thread count.

  if (const StepResult stop = check_instance_given(run))
    return *stop;
  return run_solve(run);
}

}} // namespace beers::app
