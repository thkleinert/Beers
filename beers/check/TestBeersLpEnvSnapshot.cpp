// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The engine's snapshot of the environment (beers/lp/Env.h) is taken when
// the first engine is built, not when the library loads: values a program
// sets with setenv before it builds its first engine are the ones the
// engine and its adapter read (the cycle counters' switch, the probe LP
// census path), and a later change is not seen.
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>

#include "beers/lp/DualSimplex.h"
#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"
#include "beers/lp_iface/LpRequestDump.h"

#include "TestUtil.hpp"

namespace {
using beers_test::quiet::check;
bool same(const char* a, const char* b) {
  return a && b && std::strcmp(a, b) == 0;
}
}  // namespace

int main() {
  setenv("BEERS_LP_TIMERS", "1", 1);
  setenv("BEERS_LP_PROBE_LOG", "census-before.log", 1);
  check(!beers::lp::timersOn(), "the cycle counters are off before the first engine");
  {
    beers::lp::DualSimplex first;
    (void)first;
  }
  check(beers::lp::timersOn(), "BEERS_LP_TIMERS set before the first engine is seen");
  check(same(beers::lp::envValue("BEERS_LP_PROBE_LOG"), "census-before.log") &&
            same(lpProbeLogPath(), "census-before.log"),
        "BEERS_LP_PROBE_LOG set before the first engine is seen");
  setenv("BEERS_LP_PROBE_LOG", "census-after.log", 1);
  check(same(lpProbeLogPath(), "census-before.log"),
        "a change after the first engine is not seen");
  std::cout << "failures=" << beers_test::failures << '\n';
  return beers_test::failures ? 1 : 0;
}
