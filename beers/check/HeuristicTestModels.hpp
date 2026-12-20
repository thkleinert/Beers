// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Small bilevel LP models for the unit tests of the primal
///         heuristic engines (the dual-vertex search, the greedy completion
///         and the polish), each with its bilevel optimum derived by hand.
///         A model is written as an MPS file and an aux file into a fresh
///         temporary directory and turned into its KKT reformulation with
///         the bilevel presolve, the derived dual bounds and the exact
///         strong-duality rows off, so that the KKT model is the textbook
///         one: columns leader | follower | duals, the duals in the order
///         follower rows | follower lower bounds | follower upper bounds,
///         one stationarity row per follower column after the primal rows.
///         Test-side only.
// -----------------------------------------------------------------------------

#ifndef BEERS_CHECK_HEURISTIC_TEST_MODELS_HPP
#define BEERS_CHECK_HEURISTIC_TEST_MODELS_HPP 1

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unistd.h>

#include <beers/core/kkt_model.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/util/det_effort.hpp>

#include "beers/lp_data/Highs.h"

namespace heuristic_test_models
{
  // Bard's example (min x - 4y, follower min y):
  //   leader    x in [0, 10]
  //   follower  y >= 0, rows R1..R4 (all follower rows)
  //     R1  -x -  y <= -3        R3  2x + y <= 12
  //     R2 -2x +  y <=  0        R4  3x - 2y <= 4
  // The follower's response is y(x) = max(3 - x, (3x - 4)/2, 0), defined
  // where it is at most min(2x, 12 - 2x), i.e. for x in [1, 4].  On [1, 2]
  // R1 binds and F = 5x - 12; on [2, 4] R4 binds and F = 8 - 5x.  The
  // bilevel optimum is x = 4, y = 4, F = -12; the other end of the R1
  // branch is x = 1, y = 2, F = -7.  The high-point relaxation's optimum
  // is x = 3, y = 6, F = -21 (R2 and R3 tight), not bilevel feasible.
  //
  // KKT columns: x, y, lambda_0..lambda_3 (R1..R4), mu_y (y >= 0).  The
  // stationarity row reads lambda_0 - lambda_1 - lambda_2 + 2 lambda_3
  // + mu_y = 1, so the follower's dual polyhedron D has three vertices:
  // lambda_0 = 1 (R1 tight), lambda_3 = 1/2 (R4 tight) and mu_y = 1
  // (y = 0, infeasible with R1 and R4 together); lambda_1 and lambda_2 span
  // its rays.
  inline const char* bard_mps()
  {
    return "NAME          BARD\n"
           "ROWS\n"
           " N  OBJ\n"
           " L  R1\n"
           " L  R2\n"
           " L  R3\n"
           " L  R4\n"
           "COLUMNS\n"
           "    X         OBJ            1.0\n"
           "    X         R1            -1.0\n"
           "    X         R2            -2.0\n"
           "    X         R3             2.0\n"
           "    X         R4             3.0\n"
           "    Y         OBJ           -4.0\n"
           "    Y         R1            -1.0\n"
           "    Y         R2             1.0\n"
           "    Y         R3             1.0\n"
           "    Y         R4            -2.0\n"
           "RHS\n"
           "    RHS       R1            -3.0\n"
           "    RHS       R2             0.0\n"
           "    RHS       R3            12.0\n"
           "    RHS       R4             4.0\n"
           "BOUNDS\n"
           " UP BND       X             10.0\n"
           "ENDATA\n";
  }

  // The same model with an integer leader column.
  inline const char* bard_int_mps()
  {
    return "NAME          BARDINT\n"
           "ROWS\n"
           " N  OBJ\n"
           " L  R1\n"
           " L  R2\n"
           " L  R3\n"
           " L  R4\n"
           "COLUMNS\n"
           "    MARKER                 'MARKER'                 'INTORG'\n"
           "    X         OBJ            1.0\n"
           "    X         R1            -1.0\n"
           "    X         R2            -2.0\n"
           "    X         R3             2.0\n"
           "    X         R4             3.0\n"
           "    MARKER                 'MARKER'                 'INTEND'\n"
           "    Y         OBJ           -4.0\n"
           "    Y         R1            -1.0\n"
           "    Y         R2             1.0\n"
           "    Y         R3             1.0\n"
           "    Y         R4            -2.0\n"
           "RHS\n"
           "    RHS       R1            -3.0\n"
           "    RHS       R2             0.0\n"
           "    RHS       R3            12.0\n"
           "    RHS       R4             4.0\n"
           "BOUNDS\n"
           " UP BND       X             10.0\n"
           "ENDATA\n";
  }

  inline const char* bard_aux()
  {
    return "@NUMVARS\n1\n@NUMCONSTRS\n4\n"
           "@VARSBEGIN\nY  1.0\n@VARSEND\n"
           "@CONSTRSBEGIN\nR1\nR2\nR3\nR4\n@CONSTRSEND\n";
  }

  // The tent (min -2x - y, follower max y):
  //   leader    x in [0, 2]
  //   leader rows   U1  y <= cap (couples the follower)
  //                 U2  x >= 1.5
  //   follower  y >= 0, rows
  //     T1  -x + y <= 1          T2  x + y <= 3
  // The follower's response is y(x) = min(x + 1, 3 - x).  With cap = 1.5
  // it is upper-level feasible on x <= 0.5 (excluded by U2) and on
  // x in [1.5, 2], where y = 3 - x and F = -x - 3: the bilevel optimum is
  // x = 2, y = 1, F = -5.  With cap = 0.9 no leader in [1.5, 2] has a
  // feasible response (3 - x >= 1 > 0.9) while the high-point relaxation
  // stays feasible (x = 1.5, y = 0): there is no bilevel-feasible point.
  //
  // KKT columns: x, y, lambda_0 (T1), lambda_1 (T2), mu_y.  The
  // stationarity row reads lambda_0 + lambda_1 - mu_y = 1, so D has two
  // vertices: lambda_0 = 1 (T1 tight, the pinned LP needs x <= 0.5 and is
  // infeasible) and lambda_1 = 1 (T2 tight).
  inline std::string tent_mps(const char* cap)
  {
    return std::string("NAME          TENT\n"
                       "ROWS\n"
                       " N  OBJ\n"
                       " L  U1\n"
                       " G  U2\n"
                       " L  T1\n"
                       " L  T2\n"
                       "COLUMNS\n"
                       "    X         OBJ           -2.0\n"
                       "    X         U2             1.0\n"
                       "    X         T1            -1.0\n"
                       "    X         T2             1.0\n"
                       "    Y         OBJ           -1.0\n"
                       "    Y         U1             1.0\n"
                       "    Y         T1             1.0\n"
                       "    Y         T2             1.0\n"
                       "RHS\n"
                       "    RHS       U1             ")
      + cap
      + "\n"
        "    RHS       U2             1.5\n"
        "    RHS       T1             1.0\n"
        "    RHS       T2             3.0\n"
        "BOUNDS\n"
        " UP BND       X              2.0\n"
        "ENDATA\n";
  }

  inline const char* tent_aux()
  {
    return "@NUMVARS\n1\n@NUMCONSTRS\n2\n"
           "@VARSBEGIN\nY  -1.0\n@VARSEND\n"
           "@CONSTRSBEGIN\nT1\nT2\n@CONSTRSEND\n";
  }

  // The fork (min -y1, follower min y1 + y2):
  //   leader    x in [0, 1]
  //   follower  y1, y2 >= 0, row
  //     F1  x - y1 - y2 <= 0      (y1 + y2 >= x)
  // Every y with y1 + y2 = x is a follower optimum: the follower's optimal
  // face is a segment, and the leader prefers its y1 end.
  inline const char* fork_mps()
  {
    return "NAME          FORK\n"
           "ROWS\n"
           " N  OBJ\n"
           " L  F1\n"
           "COLUMNS\n"
           "    X         F1             1.0\n"
           "    Y1        OBJ           -1.0\n"
           "    Y1        F1            -1.0\n"
           "    Y2        F1            -1.0\n"
           "RHS\n"
           "    RHS       F1             0.0\n"
           "BOUNDS\n"
           " UP BND       X              1.0\n"
           "ENDATA\n";
  }

  inline const char* fork_aux()
  {
    return "@NUMVARS\n2\n@NUMCONSTRS\n1\n"
           "@VARSBEGIN\nY1  1.0\nY2  1.0\n@VARSEND\n"
           "@CONSTRSBEGIN\nF1\n@CONSTRSEND\n";
  }

  // The KKT reformulation of a model (see the file comment), its matrix
  // column-wise: `name`.mps
  // and `name`.aux are written into a fresh temporary directory, loaded,
  // and the directory is removed again.  MIP_LP needs BEERS_ALLOW_MIP_LP,
  // which this sets.
  inline std::unique_ptr<beers::core::KktReformulation>
  build_kkt(const std::string& name, const std::string& mps,
            const std::string& aux,
            beers::core::RelaxationMode mode =
              beers::core::RelaxationMode::LP_LP)
  {
    std::string dir =
      (std::filesystem::temp_directory_path() / "beers-heur-XXXXXX").string();
    if (!mkdtemp(&dir[0]))
      throw std::runtime_error("mkdtemp failed");
    const std::string stem = dir + "/" + name;
    std::ofstream(stem + ".mps") << mps;
    std::ofstream(stem + ".aux")
      << aux << "@NAME\n" << name << "\n@MPS\n" << name << ".mps\n";
    if (mode == beers::core::RelaxationMode::MIP_LP)
      setenv("BEERS_ALLOW_MIP_LP", "1", 1);
    std::unique_ptr<beers::core::KktReformulation> kkt;
    try
      {
        kkt = std::make_unique<beers::core::KktReformulation>(
          stem + ".mps", stem + ".aux", mode);
      }
    catch (...)
      {
        std::filesystem::remove_all(dir);
        throw;
      }
    std::filesystem::remove_all(dir);
    beers::util::FeatureControlFields features;
    features.bilevel_presolve_upper_level = false;
    features.bilevel_presolve_lower_level = false;
    features.bilevel_derived_dual_bounds = false;
    features.bilevel_sd_exact_row = false;
    kkt->model().set_feature_controls(features);
    kkt->model().build_model();
    // The matrix as the heuristics see it during the solve: column-wise
    // (the rounding's row activities require it).
    const_cast<Highs&>(kkt->model().kkt_model()).ensureColwise();
    return kkt;
  }

  // Budgets in deterministic effort: the default mode, which the test
  // registrations also set (BEERS_DETERMINISTIC=1).  This sets the variable
  // when it is unset and reports the mode in force (det_effort() reads the
  // variable once per process, at its first call).
  inline bool deterministic_effort()
  {
    setenv("BEERS_DETERMINISTIC", "1", 0);
    return beers::util::det_effort();
  }
}  // namespace heuristic_test_models

#endif  // BEERS_CHECK_HEURISTIC_TEST_MODELS_HPP
