// -----------------------------------------------------------------------------
/// @file
/// @brief  The executable `beers`: the LP-LP bilevel solver on an instance
///         file, through the KKT reformulation and the native
///         complementarity branch-and-bound (no big-M).
///
///         main runs the steps of run_steps.h in order (run_main.cpp): the
///         environment check, the command line, the relaxation, the preset,
///         the instance argument and the solve.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include "run_steps.h"

int
main(int argc, char** argv)
{
  return beers::app::run_main(argc, argv);
}
