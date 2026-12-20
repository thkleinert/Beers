// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Solver::version(): the Beers version compiled into the library.
///         beers_version.h is generated at build time
///         (beers/cmake/beers-version.cmake) and rewritten only when the
///         version changes, so a new version recompiles this file alone.
// -----------------------------------------------------------------------------

#include <beers/core/solver.h>

#include <string>

#include "beers_version.h"

namespace beers
{
  namespace core
  {
const std::string&
Solver::version()
      {
        static const std::string v = BEERS_VERSION;
        return v;
      }

  } // namespace core
} // namespace beers
