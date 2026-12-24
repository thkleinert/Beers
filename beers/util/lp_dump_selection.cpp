// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The grammar of a BEERS_LP_DUMP selection (lp_dump_selection.h).
// -----------------------------------------------------------------------------

#include "beers/util/lp_dump_selection.h"

#include <sys/stat.h>

#include <string>
#include <vector>

namespace beers { namespace util {

  const char* lp_dump_class_name(int cls)
  {
    static const char* const kNames[kLpDumpClassCount] = {
      "none", "root", "tree", "probe", "cleanup", "face", "other"};
    return cls >= 0 && cls < kLpDumpClassCount ? kNames[cls] : "unknown";
  }

  namespace
  {
bool parse_count(const std::string& s, int64_t& out) {
  if (s.empty() || s.size() > 18) return false;
  int64_t v = 0;
  for (char c : s) {
    if (c < '0' || c > '9') return false;
    v = v * 10 + (c - '0');
  }
  if (v < 1) return false;
  out = v;
  return true;
}

int class_from_name(const std::string& name) {
  for (int c = 1; c < kLpDumpClassCount; ++c)
    if (name == lp_dump_class_name(c)) return c;
  if (name == "any") return kLpDumpAnyClass;
  return -1;
}

bool is_directory(const std::string& path) {
  struct stat st;
  return stat(path.c_str(), &st) == 0 && (st.st_mode & S_IFMT) == S_IFDIR;
}

}  // namespace

LpDumpSelection parse_lp_dump_selection(const char* raw) {
  LpDumpSelection c;
  if (raw == nullptr) return c;
  c.set = true;
  c.value = raw;
  std::vector<std::string> items;
  size_t start = 0;
  for (;;) {
    const size_t comma = c.value.find(',', start);
    items.push_back(c.value.substr(start, comma - start));
    if (comma == std::string::npos) break;
    start = comma + 1;
  }
  if (items.size() < 2 || items[0].empty()) {
    c.error = "expected <directory>,<class>:<occurrences>[,...] "
              "(beers/docs/lp_request_dump.md)";
    return c;
  }
  c.dir = items[0];
  if (!is_directory(c.dir)) {
    c.error = "'" + c.dir + "' is not an existing directory";
    return c;
  }
  for (size_t k = 1; k < items.size(); ++k) {
    const std::string& item = items[k];
    const size_t colon = item.find(':');
    if (colon == std::string::npos) {
      c.error = "item '" + item + "' is not <class>:<occurrences>";
      return c;
    }
    const std::string name = item.substr(0, colon);
    const std::string sel = item.substr(colon + 1);
    if (name == "stop") {
      if (sel != "before" && sel != "after") {
        c.error = "stop takes 'before' or 'after', not '" + sel + "'";
        return c;
      }
      if (c.stop != 0) {
        c.error = "stop is given twice";
        return c;
      }
      c.stop = sel == "before" ? 1 : 2;
      continue;
    }
    LpDumpItem s;
    s.cls = class_from_name(name);
    if (s.cls < 0) {
      c.error = "unknown class '" + name +
                "' (root, tree, probe, cleanup, face, other, any)";
      return c;
    }
    bool ok = true;
    if (sel == "all") {
      s.last = -1;
    } else if (!sel.empty() && sel[0] == '%') {
      ok = parse_count(sel.substr(1), s.every);
    } else {
      const size_t dash = sel.find('-');
      if (dash == std::string::npos) {
        ok = parse_count(sel, s.first);
        s.last = s.first;
      } else {
        ok = parse_count(sel.substr(0, dash), s.first) &&
             parse_count(sel.substr(dash + 1), s.last) && s.last >= s.first;
      }
    }
    if (!ok) {
      c.error = "bad occurrences '" + sel +
                "' in '" + item + "' (N, N-M with N <= M, %K, all; counts from 1)";
      return c;
    }
    c.items.push_back(s);
  }
  if (c.items.empty()) {
    c.error = "no class selected";
    return c;
  }
  if (c.stop != 0)
    for (const LpDumpItem& s : c.items)
      if (!s.finite()) {
        c.error = "stop needs finite selections (N or N-M only)";
        return c;
      }
  c.valid = true;
  return c;
}


}}  // namespace beers::util
