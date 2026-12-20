// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The grammar of a BEERS_LP_DUMP selection (lp_request_dump.md):
///         `<directory>,<class>:<occurrences>[,...][,stop:before|after]`,
///         parsed into its items (beers/util/lp_dump_selection.cpp).  The
///         entry check of the environment validates a value with it
///         (beers/lp_data/EnvironmentCheck.cpp), and the request dumps
///         select with it (beers/lp_iface/LpRequestDump.cpp).
///
///         Language standard: C++11 units include this header, so it must
///         stay valid C++11.
// -----------------------------------------------------------------------------

#ifndef BEERS_UTIL_LP_DUMP_SELECTION_H
#define BEERS_UTIL_LP_DUMP_SELECTION_H 1

#include <cstdint>
#include <string>
#include <vector>

namespace beers { namespace util {

  /// The request classes a selection names, by number: 0 is none, 1 to
  /// kLpDumpClassCount - 1 are root, tree, probe, cleanup, face, other (the
  /// order of LpRequestClass, beers/lp_iface/LpRequestDump.h), and
  /// kLpDumpClassCount is `any`, the class-less counter.
  constexpr int kLpDumpClassCount = 7;
  constexpr int kLpDumpAnyClass = kLpDumpClassCount;
  /// The name of class `cls` ("none", "root", ...), "unknown" out of range.
  const char* lp_dump_class_name(int cls);

  /// One selection item: occurrences [first, last] of a class, or every
  /// `every`-th one (every > 0), or all (last < 0, every == 0).
  struct LpDumpItem
  {
    int cls = 0;
    int64_t first = 1, last = -1, every = 0;
    bool finite() const { return every == 0 && last >= 0; }
    bool matches(int64_t occurrence) const
    {
      if (every > 0) return occurrence % every == 0;
      if (last < 0) return true;
      return occurrence >= first && occurrence <= last;
    }
  };

  /// A parsed value: `set` when there was one, `valid` when it follows the
  /// grammar (else `error` says why).  `stop`: 0 none, 1 before the last
  /// selected solve, 2 after it.
  struct LpDumpSelection
  {
    bool set = false;
    bool valid = false;
    std::string value, error, dir;
    std::vector<LpDumpItem> items;
    int stop = 0;
  };

  /// `raw` parsed (nullptr: not set); the directory must exist.
  LpDumpSelection parse_lp_dump_selection(const char* raw);

}}  // namespace beers::util

#endif  // BEERS_UTIL_LP_DUMP_SELECTION_H
