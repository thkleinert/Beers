// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The relaxation modes at the C++ entry point: the KktReformulation
///         constructor admits RelaxationMode::LP_LP and MIP_LP without any
///         environment variable, and refuses every other mode (NONE, an
///         out-of-range value), so no entry point reaches a relaxation that
///         is not a KKT relaxation.
///
///         usage: beers-test-relaxation-mode <instance without extension>
// -----------------------------------------------------------------------------

#include <cstdlib>
#include <iostream>
#include <string>

#include <beers/core/kkt_reformulation.h>
#include <beers/data/default_exception.hpp>
#include <beers/data/file_handling.hpp>

#include "TestUtil.hpp"

namespace {

using Problem = beers::core::KktReformulation;
using beers::core::RelaxationMode;

using beers_test::quiet::check;

// "" when the construction succeeds, else the exception's message.
std::string construct(const std::string& path, RelaxationMode mode) {
  try {
    Problem problem(beers::util::FileHandling::get_mps_filename(path),
                    beers::util::FileHandling::get_aux_filename(path), mode);
    check(problem.relaxation_mode() == mode, "mode kept");
    return "";
  } catch (const beers::util::DefaultException& e) {
    return e.message();
  }
}

bool contains(const std::string& s, const std::string& part) {
  return s.find(part) != std::string::npos;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: " << argv[0] << " <instance>\n";
    return 2;
  }
  const std::string path = argv[1];
  for (const RelaxationMode mode :
       {RelaxationMode::LP_LP, RelaxationMode::MIP_LP}) {
    const std::string label =
        mode == RelaxationMode::LP_LP ? "LP_LP" : "MIP_LP";
    check(Problem::relaxation_refusal(mode).empty(), label + ": admitted");
    const std::string msg = construct(path, mode);
    check(msg.empty(), label + ": constructs, got '" + msg + "'");
  }
  const std::string none = construct(path, RelaxationMode::NONE);
  check(none == Problem::relaxation_refusal(RelaxationMode::NONE),
        "NONE: the constructor throws the refusal");
  check(contains(none, "relaxation mode NONE is not a KKT relaxation"),
        "NONE refused, got '" + none + "'");
  check(none.empty() || none.back() != '\n', "NONE: no trailing newline");
  const std::string cast = construct(path, static_cast<RelaxationMode>(7));
  check(contains(cast, "relaxation mode 7 is not a KKT relaxation"),
        "out-of-range mode refused, got '" + cast + "'");
  if (beers_test::failures) return 1;
  std::cout << "relaxation modes: LP_LP and MIP_LP construct without any "
               "environment variable; NONE and an out-of-range mode are "
               "refused\n";
  return 0;
}
