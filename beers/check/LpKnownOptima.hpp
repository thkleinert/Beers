// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The known statuses and optimal objectives of the check LPs
// (lp_known_optima.txt, its header says where each value comes from), for
// the engine tests that compare an answer with a known value.
#ifndef BEERS_CHECK_LP_KNOWN_OPTIMA_HPP
#define BEERS_CHECK_LP_KNOWN_OPTIMA_HPP 1

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace beers_test
{

struct KnownLp
{
  std::string name;
  std::string status;  // optimal, infeasible or unbounded
  double objective = 0;
};

// The table at `path`; empty when it cannot be read.
inline std::vector<KnownLp> readKnownOptima(const std::string& path)
{
  std::vector<KnownLp> out;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line))
    {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ls(line);
      KnownLp k;
      if (!(ls >> k.name >> k.status)) continue;
      if (k.status == "optimal") ls >> k.objective;
      out.push_back(k);
    }
  return out;
}

// The entry of `name`, or nullptr.
inline const KnownLp* findKnownLp(const std::vector<KnownLp>& table, const std::string& name)
{
  for (const KnownLp& k : table)
    if (k.name == name) return &k;
  return nullptr;
}

}  // namespace beers_test

#endif
