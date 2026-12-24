// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The executable `beers`: the bilevel solver on an instance file,
///         under the relaxation of -r (lp-lp or mip-lp), through the KKT
///         reformulation and the native complementarity branch-and-bound
///         (no big-M).
///
///         main runs the steps of run_steps.h in order (run_main.cpp): the
///         environment check, the command line, the relaxation, the preset,
///         the instance argument and the solve.
// -----------------------------------------------------------------------------

#include "run_steps.h"

int
main(int argc, char** argv)
{
  return beers::app::run_main(argc, argv);
}
