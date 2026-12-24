// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

#include "beers/lp/Config.h"

#include <cstdlib>

#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"

namespace beers { namespace lp {

const Config& Config::defaults() {
  static const Config config = [] {
    Config c;
    // The cycle counters' switch, process-wide, set here once when the
    // variable is set (a tool that called setTimers before reads the same
    // variable by the same rule).
    if (envValue("BEERS_LP_TIMERS")) setTimers(envOn("BEERS_LP_TIMERS", false));
    c.driftLog = envOn("BEERS_LP_DRIFT_LOG", c.driftLog);
    // Diagnostics: one line per ordinary dual iteration (densities of
    // rho / alphaRow / alphaCol, leaving weight and violation, ratio-test
    // outcome) and one per solve entry; the watched variables' lines.
    if (const char* e = envValue("BEERS_LP_ITLOG")) {
      c.itLog = std::fopen(e, "a");
      if (c.itLog) std::setvbuf(c.itLog, nullptr, _IOFBF, 1 << 20);
    }
    envIntList("BEERS_LP_ITLOG_VARS", c.itLogVars);
    // One line per solve: cold entry, primal infeasibilities at entry,
    // columns perturbed at entry, iterations, status.
    if (const char* path = envValue("BEERS_LP_SOLVE_LOG")) c.solveLog = std::fopen(path, "w");
    c.perturbLog = envOn("BEERS_LP_PERTURB_LOG", c.perturbLog);
    return c;
  }();
  return config;
}

}}  // namespace beers::lp
