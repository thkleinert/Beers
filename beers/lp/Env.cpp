// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

#include "beers/lp/Env.h"

#include <algorithm>
#include <cassert>
#include <cctype>
#include <climits>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

namespace beers { namespace lp {
namespace {

// Every BEERS_LP_* variable an engine file reads, and the diagnostics of
// the engine's adapter (beers/lp_iface: the node LP report, the request
// dumps, the slow-solve log and the probe LP census path it hands to the
// MIP layer); solver_options.md has a row for each.
const char* const kNames[] = {
    "BEERS_LP_DRIFT_LOG",
    "BEERS_LP_DUMP",
    "BEERS_LP_ITLOG",
    "BEERS_LP_ITLOG_VARS",
    "BEERS_LP_NODE_LP_REPORT",
    "BEERS_LP_PERTURB_LOG",
    "BEERS_LP_PROBE_LOG",
    "BEERS_LP_SLOW_LOG",
    "BEERS_LP_SOLVE_LOG",
    "BEERS_LP_TIMERS",
};

struct Snapshot {
  std::vector<std::pair<const char*, std::string>> set;  // name, value
  Snapshot() {
    for (const char* name : kNames)
      if (const char* v = std::getenv(name)) set.emplace_back(name, v);
  }
};

const Snapshot& snapshot() {
  static const Snapshot s;
  return s;
}

// The integer syntax of the bilevel env helper (beers_env_parse_integer): a
// base-10 integer with an optional sign, no whitespace, in the range of int.
bool parseInt(const char* v, long& out) {
  if (std::isspace(static_cast<unsigned char>(*v))) return false;
  char* end = nullptr;
  errno = 0;
  const long n = std::strtol(v, &end, 10);
  if (end == v || *end != '\0' || errno == ERANGE || n < INT_MIN || n > INT_MAX) return false;
  out = n;
  return true;
}

// The switch syntax of the bilevel env helper (beers_env_parse_switch).
bool parseSwitch(const char* v, bool& on) {
  std::string s(v);
  if (s.empty() || std::isspace(static_cast<unsigned char>(s.front())) ||
      std::isspace(static_cast<unsigned char>(s.back())))
    return false;
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return char(std::tolower(c)); });
  if (s == "off" || s == "false" || s == "no") {
    on = false;
    return true;
  }
  if (s == "on" || s == "true" || s == "yes") {
    on = true;
    return true;
  }
  char* end = nullptr;
  errno = 0;
  const long n = std::strtol(s.c_str(), &end, 10);
  if (end != s.c_str() + s.size() || errno == ERANGE) return false;
  on = n != 0;
  return true;
}

}  // namespace

const char* envValue(const char* name) {
  assert(std::find_if(std::begin(kNames), std::end(kNames), [&](const char* k) { return std::strcmp(k, name) == 0; }) !=
         std::end(kNames));
  for (const auto& kv : snapshot().set)
    if (std::strcmp(kv.first, name) == 0) return kv.second.c_str();
  return nullptr;
}

bool envOn(const char* name, bool dflt) {
  const char* v = envValue(name);
  if (!v) return dflt;
  bool on = dflt;
  return parseSwitch(v, on) ? on : dflt;
}

bool envIntList(const char* name, std::vector<int>& out) {
  const char* v = envValue(name);
  if (!v) return false;
  std::vector<int> items;
  const std::string s(v);
  std::size_t start = 0;
  for (;;) {
    const std::size_t comma = s.find(',', start);
    const std::string item = s.substr(start, comma - start);
    long n = 0;
    if (!parseInt(item.c_str(), n) || n < 0) return false;
    items.push_back(int(n));
    if (comma == std::string::npos) break;
    start = comma + 1;
  }
  out = items;
  return true;
}

}}  // namespace beers::lp
