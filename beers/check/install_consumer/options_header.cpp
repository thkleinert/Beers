// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// A program against the installed package that includes the options class
// by its Beers path, sets an option through setOptionValue and reads it back
// (ctest beers_install_consumer).

#include "beers/lp_data/BeersOptions.h"

int main() {
  BeersOptions options;
  if (options.setOptionValue("time_limit", 60.0) != HighsStatus::kOk) return 1;
  return options.time_limit == 60.0 && options.settings().size() == 1 ? 0 : 1;
}
