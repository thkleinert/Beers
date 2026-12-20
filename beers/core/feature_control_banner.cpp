// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The feature controls in the configuration banner and the usage
///         check (see feature_control_banner.h).
// -----------------------------------------------------------------------------

#include <beers/core/feature_control_banner.h>

#include <algorithm>
#include <utility>

namespace beers::core
{
  namespace
  {
    std::vector<std::string>
    split_names(const char* list)
    {
      std::vector<std::string> out;
      const std::string l(list);
      std::size_t start = 0;
      while (start < l.size())
        {
          std::size_t end = l.find(' ', start);
          if (end == std::string::npos) end = l.size();
          if (end > start) out.push_back(l.substr(start, end - start));
          start = end + 1;
        }
      return out;
    }

    bool
    control_on(const util::FeatureControlFields& fields, const FeatureControl& c)
    {
      if (c.type == FeatureControlType::kString)
        return fields.*c.string_field != feature_control_default(c);
      return c.type == FeatureControlType::kBool ? fields.*c.bool_field
                                                 : fields.*c.mask_field != 0;
    }
  } // namespace

  std::string
  feature_control_inactive_reason(const util::FeatureControlFields& fields,
                                  const FeatureControl& c, int threads)
  {
    if (c.parallel && threads == 1) return "one thread";
    if (!control_on(fields, c)) return "";
    for (const std::string& r : split_names(c.requires))
      {
        // `name=value`: a string control that must have that value.
        const std::size_t eq = r.find('=');
        const FeatureControl* dep = find_feature_control(r.substr(0, eq));
        if (!dep) continue;
        if (eq != std::string::npos
                ? feature_control_value(fields, *dep) != r.substr(eq + 1)
                : !control_on(fields, *dep))
          return "needs " + r;
      }
    return "";
  }

  std::vector<std::string>
  feature_control_banner_rows(
      const util::FeatureControlFields& fields, int threads,
      bool (*from_preset)(const std::string& name, const void* ctx),
      const void* ctx)
  {
    std::vector<std::string> rows;
    for (const FeatureControl& c : feature_controls())
      {
        const std::string value = feature_control_value(fields, c);
        if (value == feature_control_default(c)) continue;
        std::string origin = from_preset(c.name, ctx) ? "preset" : "explicit";
        if (c.type == FeatureControlType::kString && c.known_values)
          {
            const std::vector<std::string> known = c.known_values();
            if (std::find(known.begin(), known.end(), value) == known.end())
              origin += "; not registered, uses " + feature_control_default(c);
          }
        rows.push_back(std::string(c.name) + "=" + value + " (" + origin + ")");
      }
    if (rows.empty()) rows.push_back("all defaults");
    // No-effect rows, one per reason, in table order.  A (non-parallel)
    // control that is off itself is not listed: its setting is what the
    // run does.
    std::vector<std::pair<std::string, std::string>> groups;  // reason, names
    auto add = [&groups](const std::string& reason, const char* name) {
      for (auto& g : groups)
        if (g.first == reason)
          {
            g.second += std::string(", ") + name;
            return;
          }
      groups.emplace_back(reason, name);
    };
    for (const FeatureControl& c : feature_controls())
      {
        const std::string reason = feature_control_inactive_reason(fields, c, threads);
        if (!reason.empty()) add(reason, c.name);
      }
    for (const auto& g : groups)
      rows.push_back("no effect (" + g.first + "): " + g.second);
    return rows;
  }

  std::string
  feature_control_usage_error(
      const util::FeatureControlFields& fields, int threads,
      bool (*explicitly_on)(const std::string& name, const void* ctx),
      const void* ctx)
  {
    if (threads != 1) return "";
    std::string msg;
    for (const FeatureControl& c : feature_controls())
      if (c.parallel && control_on(fields, c) && explicitly_on(c.name, ctx))
        msg += std::string("Error: ") + c.name +
               "=on has no effect in a run with one thread; use -j >= 2 "
               "(or leave the control at its default).\n";
    return msg;
  }
} // namespace beers::core
