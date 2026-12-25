// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Portions derived from HiGHS 1.16.0 check/TestMipSolver.cpp; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.

// Presolve and postsolve fixes for wrong results (HiGHS #3234,
// #3260, #3268, #3276, #3285, #3290, #3332, #3411, #3468, #3248, #3313,
// #3714, #3786, #3819, #3883, the dual fixing part of #2962).
//
// Each case is a model from HiGHS's regression tests, or one of the same
// defect found on Beers' own instances (simple-probing-implied-bounds), on
// which presolve or postsolve produced a wrong status, a wrong objective or
// wrong duals.
// The MIP cases run with presolve on (and off where HiGHS's test checks both)
// under both simplex solvers.
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <string>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "TestUtil.hpp"

namespace {

const double kInf = kHighsInf;

bool objectiveOk(double obj, double optimum) {
  return std::fabs(obj - optimum) <= 1e-6 * std::max(1.0, std::fabs(optimum));
}

struct MipCase {
  std::string name;
  std::function<void(Highs&)> load;
  HighsModelStatus status;
  double optimum;
  std::vector<std::string> presolve;
  std::function<void(Highs&)> options;
  // also require the returned point to meet the rows, bounds and
  // integrality within the feasibility tolerances
  bool checkPoint = false;
};

void runMip(const MipCase& c) {
  for (const char* simplex : {"highs", "beers-lp"}) {
    for (const std::string& presolve : c.presolve) {
      Highs highs;
      highs.setOptionValue("output_flag", false);
      highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
      if (c.options) c.options(highs);
      c.load(highs);
      highs.setOptionValue("presolve", presolve);
      highs.run();
      const HighsModelStatus status = highs.getModelStatus();
      const double obj = highs.getInfo().objective_function_value;
      std::printf("%s %s presolve %s: %s, objective %.9g\n", c.name.c_str(),
                  simplex, presolve.c_str(),
                  highs.modelStatusToString(status).c_str(), obj);
      bool ok = status == c.status;
      if (ok && c.status == HighsModelStatus::kOptimal)
        ok = objectiveOk(obj, c.optimum);
      if (ok && c.checkPoint) {
        const HighsInfo& info = highs.getInfo();
        std::printf(
            "%s %s presolve %s: primal infeasibility %g, integrality "
            "violation %g\n",
            c.name.c_str(), simplex, presolve.c_str(),
            info.max_primal_infeasibility, info.max_integrality_violation);
        ok = info.max_primal_infeasibility >= 0 &&
             info.max_primal_infeasibility <= 1e-6 &&
             info.max_integrality_violation >= 0 &&
             info.max_integrality_violation <= 1e-6;
      }
      beers_test::check(ok, c.name + " with " + simplex + ", presolve " +
                                presolve);
      highs.resetGlobalScheduler(true);
    }
  }
}

using beers_test::pass_lp;

void readFile(Highs& highs, const char* file) {
  if (highs.readModel(file) != HighsStatus::kOk)
    beers_test::check(false, std::string("read ") + file);
}

// Writes a model given as MPS text to a file of the given name in the working
// directory, reads it and removes the file.
void readMpsText(Highs& highs, const std::string& name, const char* text) {
  const std::string file = name + ".mps";
  {
    std::ofstream out(file);
    out << text;
  }
  if (highs.readModel(file) != HighsStatus::kOk)
    beers_test::check(false, "read " + file);
  std::remove(file.c_str());
}

// HiGHS issue 3740, model A: 37 rows, 21 binary columns, zero objective, 26
// feasible points.
const char* const kIssue3740AMps = R"(NAME
ROWS
 N  NoObj
 L  r0
 L  r1
 L  r2
 L  r3
 L  r4
 L  r5
 L  r6
 L  r7
 L  r8
 L  r9
 L  r10
 L  r11
 L  r12
 L  r13
 L  r14
 L  r15
 L  r16
 L  r17
 L  r18
 L  r19
 L  r20
 L  r21
 L  r22
 L  r23
 L  r24
 L  r25
 L  r26
 L  r27
 L  r28
 L  r29
 L  r30
 L  r31
 L  r32
 L  r33
 L  r34
 L  r35
 L  r36
COLUMNS
    MARK0000  'MARKER'                 'INTORG'
    c0        r0        -1
    c0        r1        1
    c0        r10       -1
    c0        r21       1
    c1        r17       -1
    c1        r29       1
    c2        r0        -1
    c2        r1        1
    c2        r2        1
    c2        r10       1
    c2        r11       -1
    c2        r21       -1
    c3        r17       1
    c3        r18       -1
    c3        r29       -1
    c3        r30       1
    c4        r0        -1
    c4        r1        1
    c4        r2        1
    c4        r3        1
    c4        r10       -1
    c4        r11       1
    c4        r12       -1
    c4        r21       1
    c4        r22       1
    c5        r17       -1
    c5        r18       1
    c5        r19       -1
    c5        r29       1
    c5        r30       -1
    c5        r31       1
    c6        r0        -1
    c6        r1        1
    c6        r2        1
    c6        r3        1
    c6        r4        1
    c6        r12       1
    c6        r22       -1
    c6        r23       1
    c7        r18       -1
    c7        r19       1
    c7        r20       -1
    c7        r30       1
    c7        r31       -1
    c8        r0        -1
    c8        r1        1
    c8        r2        1
    c8        r3        1
    c8        r4        1
    c8        r5        1
    c8        r12       -1
    c8        r22       1
    c8        r23       -1
    c8        r24       1
    c9        r19       -1
    c9        r20       1
    c9        r31       1
    c10       r0        -1
    c10       r1        1
    c10       r2        1
    c10       r3        1
    c10       r4        1
    c10       r5        1
    c10       r6        1
    c10       r23       1
    c10       r24       -1
    c10       r25       1
    c10       r32       1
    c11       r0        -1
    c11       r2        1
    c11       r3        1
    c11       r4        1
    c11       r5        1
    c11       r6        1
    c11       r7        1
    c11       r24       1
    c11       r25       -1
    c11       r26       1
    c11       r33       1
    c12       r0        -1
    c12       r3        1
    c12       r4        1
    c12       r5        1
    c12       r6        1
    c12       r7        1
    c12       r8        1
    c12       r25       1
    c12       r26       -1
    c12       r27       1
    c13       r0        -1
    c13       r4        1
    c13       r5        1
    c13       r6        1
    c13       r7        1
    c13       r8        1
    c13       r9        1
    c13       r13       -1
    c13       r26       1
    c13       r27       -1
    c14       r0        -1
    c14       r5        1
    c14       r6        1
    c14       r7        1
    c14       r8        1
    c14       r9        1
    c14       r13       1
    c14       r14       -1
    c14       r27       1
    c14       r28       1
    c15       r0        -1
    c15       r6        1
    c15       r7        1
    c15       r8        1
    c15       r9        1
    c15       r13       -1
    c15       r14       1
    c15       r15       -1
    c15       r28       -1
    c16       r0        -1
    c16       r7        1
    c16       r8        1
    c16       r9        1
    c16       r14       -1
    c16       r15       1
    c16       r16       -1
    c16       r28       1
    c17       r0        -1
    c17       r8        1
    c17       r9        1
    c17       r15       -1
    c17       r16       1
    c17       r34       1
    c18       r0        -1
    c18       r9        1
    c18       r35       1
    c19       r32       -1
    c19       r33       -1
    c19       r36       1
    c20       r34       -1
    c20       r35       -1
    c20       r36       1
    MARK0001  'MARKER'                 'INTEND'
RHS
    RHS_V     r0        -11
    RHS_V     r1        5
    RHS_V     r2        5
    RHS_V     r3        5
    RHS_V     r4        5
    RHS_V     r5        5
    RHS_V     r6        5
    RHS_V     r7        5
    RHS_V     r8        5
    RHS_V     r9        5
    RHS_V     r21       1
    RHS_V     r22       1
    RHS_V     r23       1
    RHS_V     r24       1
    RHS_V     r25       1
    RHS_V     r26       1
    RHS_V     r27       1
    RHS_V     r28       1
    RHS_V     r29       1
    RHS_V     r30       1
    RHS_V     r31       1
    RHS_V     r36       1
BOUNDS
 BV BOUND     c0
 BV BOUND     c1
 BV BOUND     c2
 BV BOUND     c3
 BV BOUND     c4
 BV BOUND     c5
 BV BOUND     c6
 BV BOUND     c7
 BV BOUND     c8
 BV BOUND     c9
 BV BOUND     c10
 BV BOUND     c11
 BV BOUND     c12
 BV BOUND     c13
 BV BOUND     c14
 BV BOUND     c15
 BV BOUND     c16
 BV BOUND     c17
 BV BOUND     c18
 BV BOUND     c19
 BV BOUND     c20
ENDATA
)";

// HiGHS issue 3740, model B: 18 rows, 11 binary columns, zero objective, the
// unique feasible point x = (1, 1, 0, 0, 1, 1, 0, 1, 1, 0, 1).
const char* const kIssue3740BMps = R"(NAME
ROWS
 N  NoObj
 L  r0
 L  r1
 L  r2
 L  r3
 L  r4
 L  r5
 L  r6
 L  r7
 L  r8
 L  r9
 L  r10
 L  r11
 L  r12
 L  r13
 L  r14
 L  r15
 L  r16
 L  r17
COLUMNS
    MARK0000  'MARKER'                 'INTORG'
    c0        r0        -1
    c0        r1        1
    c0        r2        1
    c0        r7        -1
    c1        r0        -1
    c1        r1        1
    c1        r2        1
    c1        r3        1
    c1        r7        1
    c1        r8        -1
    c1        r10       1
    c2        r0        -1
    c2        r1        1
    c2        r2        1
    c2        r3        1
    c2        r4        1
    c2        r7        -1
    c2        r8        1
    c2        r10       -1
    c2        r11       1
    c2        r13       1
    c3        r0        -1
    c3        r1        1
    c3        r2        1
    c3        r3        1
    c3        r4        1
    c3        r8        -1
    c3        r10       1
    c3        r11       -1
    c3        r14       1
    c4        r0        -1
    c4        r2        1
    c4        r3        1
    c4        r4        1
    c4        r5        1
    c4        r9        -1
    c4        r11       1
    c5        r0        -1
    c5        r3        1
    c5        r4        1
    c5        r5        1
    c5        r6        1
    c5        r9        -1
    c6        r0        -1
    c6        r5        1
    c6        r6        1
    c6        r12       1
    c7        r0        -1
    c7        r5        1
    c7        r6        1
    c7        r15       1
    c8        r0        -1
    c8        r6        1
    c8        r12       1
    c8        r16       1
    c9        r13       -1
    c9        r14       -1
    c9        r17       1
    c10       r15       -1
    c10       r16       -1
    c10       r17       1
    MARK0001  'MARKER'                 'INTEND'
RHS
    RHS_V     r0        -6
    RHS_V     r1        3
    RHS_V     r2        4
    RHS_V     r3        4
    RHS_V     r4        3
    RHS_V     r5        3
    RHS_V     r6        3
    RHS_V     r9        -1
    RHS_V     r10       1
    RHS_V     r11       1
    RHS_V     r12       1
    RHS_V     r17       1
BOUNDS
 BV BOUND     c0
 BV BOUND     c1
 BV BOUND     c2
 BV BOUND     c3
 BV BOUND     c4
 BV BOUND     c5
 BV BOUND     c6
 BV BOUND     c7
 BV BOUND     c8
 BV BOUND     c9
 BV BOUND     c10
ENDATA
)";

// HiGHS issue 3633: x8 is free, but r0 and r2 imply x8 = -6. Optimum 22.5 at
// x = (-2, 4.25, 3, 5, 1, -91/48, 1, 607/48, -6, -6, 6, 1, 2.5).
const char* const kIssue3633Mps = R"(NAME zeroentry
ROWS
 N obj
 L r0
 E r1
 L r2
 E r3
 L r4
 G r5
 L r6
 E r7
 L r8
COLUMNS
    x0    r1    2
    x1    r1    0.5
    x1    r3    1
    MARKER    'MARKER'    'INTORG'
    x2    r0    -3
    x2    r5    -4
    x2    r8    -4
    x3    r3    -2
    x3    r4    -1
    x4    r7    -2
    MARKER    'MARKER'    'INTEND'
    x5    r5    -3
    x5    r6    2
    MARKER    'MARKER'    'INTORG'
    x6    r3    2
    x6    r7    -1
    MARKER    'MARKER'    'INTEND'
    x7    r6    2
    x8    r0    -2
    x8    r2    -2
    x8    r3    2
    x8    r8    4
    MARKER    'MARKER'    'INTORG'
    x9    obj    -3.75
    x9    r2    -4
    x10    r3    0.5
    x11    r8    3
    MARKER    'MARKER'    'INTEND'
    x12    r5    -0.25
    x12    r8    -4
RHS
    RHS    r0    3
    RHS    r1    -1.875
    RHS    r2    39
    RHS    r3    -12.75
    RHS    r4    -5
    RHS    r5    -6.9375
    RHS    r6    22
    RHS    r7    -3
    RHS    r8    -40
RANGES
    RNG    r2    3
    RNG    r4    1.5
    RNG    r6    0.5
    RNG    r8    4
BOUNDS
 LO BND x0 -2
 LO BND x1 4.25
 MI BND x2
 UI BND x2 3
 FR BND x3
 LI BND x4 0
 MI BND x5
 UP BND x5 3.25
 FR BND x6
 FR BND x7
 FR BND x8
 LI BND x9 -6
 LI BND x10 2
 UI BND x10 6
 LI BND x11 1
 LO BND x12 2.5
 UP BND x12 2.75
ENDATA
)";

}  // namespace

int main() {
  std::vector<MipCase> cases;

  // #3234: inequality strengthening in double precision gave a wrong optimum.
  cases.push_back({"issue-2900",
                   [](Highs& h) { readFile(h, BEERS_ISSUE2900_MPS); },
                   HighsModelStatus::kOptimal,
                   294856559.369,
                   {"off", "on"},
                   nullptr});

  // #3260: simple probing substituted with implied bounds that an earlier
  // substitution of the same row had changed.
  cases.push_back({"pr-3260",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "pr-3260";
                     lp.num_col_ = 3;
                     lp.num_row_ = 2;
                     lp.col_cost_ = {0, 0, 0};
                     lp.col_lower_ = {0, 0, -3};
                     lp.col_upper_ = {0, 1, 0};
                     lp.row_lower_ = {-1, -1};
                     lp.row_upper_ = {-1, -1};
                     lp.a_matrix_.start_ = {0, 2, 4, 6};
                     lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
                     lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1};
                     lp.integrality_ = {HighsVarType::kInteger,
                                        HighsVarType::kInteger,
                                        HighsVarType::kContinuous};
                     pass_lp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   0.0,
                   {"on"},
                   nullptr});

  // The same defect when a fixed column comes first in the row: simple
  // probing on -3 b + 4 z + y = 0 (b binary, z fixed at 0, y in [0, 4])
  // meets the right-hand side only with y's implied upper bound 3, derived
  // from y + z <= 3.  Removing z first resets the implied bounds derived
  // from the rows z appears in; substituting y with its box [0, 4] gives
  // y = 4 b, so b = 1 looks infeasible and the optimum b = 1, y = 3
  // (objective -1) is cut off.
  cases.push_back({"simple-probing-implied-bounds",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "simple-probing-implied-bounds";
                     lp.num_col_ = 3;  // b, z, y
                     lp.num_row_ = 2;
                     lp.col_cost_ = {-1, 0, 0};
                     lp.col_lower_ = {0, 0, 0};
                     lp.col_upper_ = {1, 0, 4};
                     lp.row_lower_ = {-kInf, 0};
                     lp.row_upper_ = {3, 0};
                     lp.a_matrix_.format_ = MatrixFormat::kColwise;
                     lp.a_matrix_.start_ = {0, 1, 3, 5};
                     lp.a_matrix_.index_ = {1, 0, 1, 0, 1};
                     lp.a_matrix_.value_ = {-3, 1, 4, 1, 1};
                     lp.integrality_ = {HighsVarType::kInteger,
                                        HighsVarType::kInteger,
                                        HighsVarType::kContinuous};
                     pass_lp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   -1.0,
                   {"off", "on"},
                   nullptr});

  // #3268: substituting an integer column by an implied-integer one lost
  // the integrality.
  cases.push_back({"pr-3268",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "pr-3268";
                     lp.num_col_ = 5;
                     lp.num_row_ = 3;
                     lp.sense_ = ObjSense::kMaximize;
                     lp.col_cost_ = {0, 0, 0, 0, 0};
                     lp.col_lower_ = {-1, -1, -2, 0, 1};
                     lp.col_upper_ = {kInf, 0, 0, 1, 2};
                     lp.row_lower_ = {-kInf, -4, 2};
                     lp.row_upper_ = {-5, -4, 2};
                     lp.a_matrix_.start_ = {0, 2, 4, 6, 8, 10};
                     lp.a_matrix_.index_ = {1, 2, 0, 1, 0, 1, 0, 2, 1, 2};
                     lp.a_matrix_.value_ = {2, -2, 1, -6, 3, 2, -1, 1, -2, 1};
                     lp.integrality_ = {
                         HighsVarType::kContinuous, HighsVarType::kInteger,
                         HighsVarType::kInteger, HighsVarType::kInteger,
                         HighsVarType::kSemiInteger};
                     pass_lp(h, lp);
                   },
                   HighsModelStatus::kInfeasible,
                   0.0,
                   {"on"},
                   nullptr});

  // #3276: a new implied-integer column kept a weaker bound than its
  // fractional implied bound (HiGHS issue 3274).
  cases.push_back({"issue-3274-1",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "issue-3274-1";
                     lp.num_col_ = 4;
                     lp.num_row_ = 3;
                     lp.col_cost_ = {0, 1, 0, 0};
                     lp.col_lower_ = {-kInf, -kInf, 0, 0};
                     lp.col_upper_ = {kInf, kInf, kInf, kInf};
                     lp.row_lower_ = {0, 0, -12};
                     lp.row_upper_ = {kInf, 0, kInf};
                     lp.a_matrix_.start_ = {0, 1, 2, 5, 7};
                     lp.a_matrix_.index_ = {1, 0, 0, 1, 2, 1, 2};
                     lp.a_matrix_.value_ = {1, 1, -1, 1, -68, -1, -1};
                     lp.integrality_ = {
                         HighsVarType::kInteger, HighsVarType::kInteger,
                         HighsVarType::kContinuous, HighsVarType::kInteger};
                     pass_lp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   0.0,
                   {"on", "off"},
                   nullptr});
  cases.push_back({"issue-3274-2",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "issue-3274-2";
                     lp.num_col_ = 3;
                     lp.num_row_ = 2;
                     lp.col_cost_ = {1, 0, 0};
                     lp.col_lower_ = {1, -kInf, -kInf};
                     lp.col_upper_ = {3, 1, kInf};
                     lp.row_lower_ = {13, 0};
                     lp.row_upper_ = {kInf, 0};
                     lp.a_matrix_.start_ = {0, 2, 4, 5};
                     lp.a_matrix_.index_ = {0, 1, 0, 1, 1};
                     lp.a_matrix_.value_ = {9, 1, 7, -1, -1};
                     lp.integrality_ = {HighsVarType::kSemiContinuous,
                                        HighsVarType::kInteger,
                                        HighsVarType::kInteger};
                     pass_lp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   1.0,
                   {"on", "off"},
                   nullptr});

  // #3285: dominated-column analysis applied an infinite bound prediction.
  cases.push_back({"presolve-free-integer-column",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "presolve-free-integer-column";
                     lp.num_col_ = 6;
                     lp.num_row_ = 2;
                     lp.col_cost_ = {-50, 0, 0, -3, 5, 0};
                     lp.col_lower_ = {-kInf, -kInf, -kInf, 0, 0, -3};
                     lp.col_upper_ = {9, kInf, kInf, 6, 1, 6};
                     lp.row_lower_ = {-kInf, -2};
                     lp.row_upper_ = {-6, -2};
                     lp.a_matrix_.format_ = MatrixFormat::kColwise;
                     lp.a_matrix_.start_ = {0, 1, 3, 4, 5, 6, 7};
                     lp.a_matrix_.index_ = {1, 0, 1, 1, 1, 1, 0};
                     lp.a_matrix_.value_ = {-1, -1, -1, -3, 1, 4, -1};
                     lp.integrality_ = {
                         HighsVarType::kContinuous, HighsVarType::kContinuous,
                         HighsVarType::kInteger,    HighsVarType::kInteger,
                         HighsVarType::kInteger,    HighsVarType::kInteger};
                     pass_lp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   -468.0,
                   {"on"},
                   nullptr});

  // #3290: dominated-column analysis tested the second bound of a column it
  // had already fixed. HiGHS's model; it is solved correctly without the
  // fix too, so it only guards against a regression here.
  cases.push_back(
      {"dominated-column-double-fixing",
       [](Highs& h) {
         HighsLp lp;
         lp.model_name_ = "dominated-column-double-fixing";
         lp.num_col_ = 12;
         lp.num_row_ = 10;
         lp.col_cost_ = {-6, -4, 4, 8, 1, 5, -3, -3, -10, 4, 0, 0};
         lp.col_lower_.assign(lp.num_col_, 0);
         lp.col_upper_.assign(lp.num_col_, 1);
         lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
         lp.row_lower_ = {-kInf, -kInf, -kInf, -kInf, -kInf,
                          -2,    -kInf, -kInf, -1,    -kInf};
         lp.row_upper_ = {3, -2, 3, 1, 4, -2, -1, 4, -1, 1};
         lp.a_matrix_.format_ = MatrixFormat::kColwise;
         lp.a_matrix_.start_ = {0, 2, 8, 11, 13, 14, 17, 20, 23, 27, 30, 33, 38};
         lp.a_matrix_.index_ = {5, 9, 1, 3, 4, 5, 6, 8, 1, 4, 5, 5, 8,
                                2, 1, 6, 7, 2, 7, 8, 1, 4, 8, 1, 3, 4,
                                9, 4, 5, 6, 1, 8, 9, 4, 6, 7, 8, 9};
         lp.a_matrix_.value_ = {-4, 1,  -1, -4, -3, 1,  -1, 3,  4,  1,
                                -4, -1, 1,  -1, -2, 1,  -1, -2, -1, -4,
                                -1, -4, -2, -3, 1,  -1, -1, 4,  4,  -1,
                                1,  4,  -1, -2, -1, 1,  3,  1};
         pass_lp(h, lp);
       },
       HighsModelStatus::kInfeasible,
       0.0,
       {"off", "on"},
       nullptr});

  // #3332: implied row-dual bounds survived the loss of the dual side they
  // were derived from.
  cases.push_back({"implied-row-dual-bound-invalidation",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "implied-row-dual-bound-invalidation";
                     lp.num_col_ = 6;
                     lp.num_row_ = 2;
                     lp.col_cost_ = {0, 0, 0, 0, 4, -2};
                     lp.col_lower_ = {-kInf, -5, 0, -5, 0, 0};
                     lp.col_upper_ = {-10, kInf, kInf, 5, 7, 2};
                     lp.row_lower_ = {-13, 11};
                     lp.row_upper_ = {kInf, 11};
                     lp.integrality_ = {
                         HighsVarType::kInteger,    HighsVarType::kInteger,
                         HighsVarType::kInteger,    HighsVarType::kContinuous,
                         HighsVarType::kInteger,    HighsVarType::kInteger};
                     lp.a_matrix_.format_ = MatrixFormat::kColwise;
                     lp.a_matrix_.start_ = {0, 2, 4, 5, 6, 8, 10};
                     lp.a_matrix_.index_ = {0, 1, 0, 1, 1, 1, 0, 1, 0, 1};
                     lp.a_matrix_.value_ = {-3, 1, -1, -1, -2, -1, -8, 1, -1, 10};
                     pass_lp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   -4.0,
                   {"on", "off"},
                   nullptr});

  // #3468: inequality strengthening dropped small terms and derived an
  // invalid coefficient (optimum 21166, wrong answer 23138).
  cases.push_back({"issue-3461",
                   [](Highs& h) { readFile(h, BEERS_ISSUE3461_MPS); },
                   HighsModelStatus::kOptimal,
                   21166.0,
                   {"on"},
                   [](Highs& h) {
                     h.setOptionValue("mip_rel_gap", 0.0);
                     h.setOptionValue("mip_abs_gap", 0.0);
                   }});

  // #3714: simple probing on r3 substitutes x8 = -6 + 0 x4, the scale 0
  // coming from x8's coinciding implied bounds. The zero coefficients of x4
  // it stored made the dynamism of r8 NaN, the forcing-row test passed and
  // fixed x2 and x12, and presolve declared the model infeasible.
  cases.push_back(
      {"issue-3633",
       [](Highs& h) { readMpsText(h, "issue-3633", kIssue3633Mps); },
       HighsModelStatus::kOptimal,
       22.5,
       {"off", "on"},
       nullptr});

  // #3819: probing and enumeration record clique-table substitutions, and
  // clique merging deletes rows that rely on them. A substitution one of
  // whose columns was fixed later was skipped after the fixed column was
  // removed, leaving the other column free: presolve claimed infeasibility
  // (model A) or returned an infeasible point as optimal (model B).
  cases.push_back(
      {"issue-3740-A",
       [](Highs& h) { readMpsText(h, "issue-3740-A", kIssue3740AMps); },
       HighsModelStatus::kOptimal,
       0.0,
       {"off", "on"},
       nullptr,
       true});
  cases.push_back(
      {"issue-3740-B",
       [](Highs& h) { readMpsText(h, "issue-3740-B", kIssue3740BMps); },
       HighsModelStatus::kOptimal,
       0.0,
       {"off", "on"},
       nullptr,
       true});

  // #3883: scaling a row or column by a factor that is not a power of two
  // scaled the activity bounds as a whole while each coefficient was rounded
  // on its own; with the huge implied bound of c2 the residue rounded the
  // integer bound of the scaled c4 past the optimum (HiGHS issue 3866,
  // objective 129.3515625 instead of 128.125).
  cases.push_back({"presolve-scaled-row-activity",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "presolve-scaled-row-activity";
                     lp.num_col_ = 6;
                     lp.num_row_ = 3;
                     lp.col_cost_ = {-256,     0,    35.84375,
                                     0.390625, 2.75, 3.71875};
                     lp.col_lower_ = {-8192, -kInf, -kInf, 6, -kInf, 3};
                     lp.col_upper_ = {kInf, kInf, 5, 12, -1, 4};
                     lp.row_lower_ = {-95, -23.125, 148.40625};
                     lp.row_upper_ = {-94.9375, -23.109375, 148.40625};
                     lp.a_matrix_.format_ = MatrixFormat::kColwise;
                     lp.a_matrix_.start_ = {0, 1, 3, 5, 6, 7, 8};
                     lp.a_matrix_.index_ = {0, 0, 1, 1, 2, 1, 2, 2};
                     lp.a_matrix_.value_ = {-1024,   -0.5,    0.5, 0.125,
                                            35.8125, -2.4375, 3,   2.71875};
                     lp.integrality_ = {
                         HighsVarType::kContinuous, HighsVarType::kInteger,
                         HighsVarType::kInteger,    HighsVarType::kContinuous,
                         HighsVarType::kContinuous, HighsVarType::kInteger};
                     pass_lp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   128.125,
                   {"off", "on"},
                   nullptr,
                   true});
  // The same defect made presolve declare this feasible model infeasible.
  cases.push_back(
      {"presolve-scaled-row-activity-infeasible",
       [](Highs& h) {
         HighsLp lp;
         lp.model_name_ = "presolve-scaled-row-activity-infeasible";
         lp.num_col_ = 9;
         lp.num_row_ = 5;
         lp.offset_ = 18;
         lp.col_cost_ = {8.46875, 0.59765625, -0.75, -1.25390625, -224,
                         0.03125, 0.03125,    0.125, 0.44140625};
         lp.col_lower_ = {-kInf, -7.015625, -kInf, 2, -16384,
                          -kInf, -kInf,     -kInf, 4};
         lp.col_upper_ = {4, -6.984375, -1, 2, kInf, 13, kInf, kInf, 10};
         lp.row_lower_ = {-47.03125, 55.171875, -39.55859375, -kInf, 13.875};
         lp.row_upper_ = {-46.96875, 55.171875, -39.54296875, -27, 13.875};
         lp.a_matrix_.format_ = MatrixFormat::kColwise;
         lp.a_matrix_.start_ = {0, 2, 3, 4, 5, 6, 7, 9, 10, 11};
         lp.a_matrix_.index_ = {2, 4, 1, 4, 4, 0, 1, 0, 2, 3, 2};
         lp.a_matrix_.value_ = {0.125, 4.96875, -6.875, 3,  0.984375, -512,
                                1,     -0.5,    0.5,    -1, -7.0625};
         lp.integrality_ = {
             HighsVarType::kInteger,    HighsVarType::kContinuous,
             HighsVarType::kContinuous, HighsVarType::kInteger,
             HighsVarType::kContinuous, HighsVarType::kContinuous,
             HighsVarType::kInteger,    HighsVarType::kContinuous,
             HighsVarType::kContinuous};
         pass_lp(h, lp);
       },
       HighsModelStatus::kOptimal,
       67573.0 / 4096.0,
       {"off", "on"},
       nullptr,
       true});

  // #2962 (its dual fixing part): a zero-cost column without down locks
  // and without a lower bound, y in min -x, x + y <= 5, 2 y - x <= 8,
  // x in [0, 10], y <= 10.  The forcing-column rule removes such a column
  // with its rows first, so the case runs with that rule off
  // (presolve_rule_off bit 2^7).  Dual fixing fixed y at -inf and reported
  // the model unbounded or infeasible; y is dual feasible at any value, so
  // it is not fixed.  The optimum x = 10 (objective -10).
  cases.push_back(
      {"dual-fixing-zero-cost-infinite-side",
       [](Highs& h) {
         HighsLp lp;
         lp.model_name_ = "dual-fixing-zero-cost-infinite-side";
         lp.num_col_ = 2;  // x, y
         lp.num_row_ = 2;
         lp.col_cost_ = {-1, 0};
         lp.col_lower_ = {0, -kInf};
         lp.col_upper_ = {10, 10};
         lp.row_lower_ = {-kInf, -kInf};
         lp.row_upper_ = {5, 8};
         lp.a_matrix_.format_ = MatrixFormat::kColwise;
         lp.a_matrix_.start_ = {0, 2, 4};
         lp.a_matrix_.index_ = {0, 1, 0, 1};
         lp.a_matrix_.value_ = {1, -1, 1, 2};
         lp.integrality_ = {HighsVarType::kInteger,
                            HighsVarType::kContinuous};
         pass_lp(h, lp);
       },
       HighsModelStatus::kOptimal,
       -10.0,
       {"off", "on"},
       [](Highs& h) {
         h.setOptionValue("presolve_rule_off",
                          HighsInt{1} << kPresolveRuleForcingCol);
       }});

  for (const MipCase& c : cases) runMip(c);

  // #3411: worst-case integer bounds rounded with the unscaled tolerance
  // fixed a column where the row is violated (HiGHS issue 3389). Either
  // optimum is valid within the MIP feasibility tolerance.
  {
    const double tol = 1.0 / (1 << 20);
    const double coeff = 2 / tol;
    for (int variant = 0; variant < 2; ++variant) {
      HighsLp lp;
      lp.num_col_ = 2;
      lp.num_row_ = 4;
      lp.sense_ = ObjSense::kMaximize;
      lp.col_cost_ = {1, 0};
      lp.col_lower_ = {0, 0};
      lp.col_upper_ = {3, 3};
      lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
      lp.a_matrix_.format_ = MatrixFormat::kColwise;
      lp.a_matrix_.start_ = {0, 2, 6};
      lp.a_matrix_.index_ = {0, 1, 0, 1, 2, 3};
      if (variant == 0) {
        lp.row_lower_ = {-0.5 * coeff, -kInf, 1, -kInf};
        lp.row_upper_ = {kInf, 0.5 * coeff - 1, kInf, 1};
        lp.a_matrix_.value_ = {-coeff, -coeff, 1.5 * coeff - 1,
                               1.5 * coeff - 1, 1, 1};
      } else {
        lp.row_lower_ = {-(1 - 0.5 * tol), -coeff * (1 - 0.125 * tol), 1,
                         -kInf};
        lp.row_upper_ = {kInf, kInf, kInf, 1};
        lp.a_matrix_.value_ = {-1, -coeff, 1, coeff, 1, 1};
      }
      const std::string name =
          variant == 0 ? "issue-3389" : "issue-3389-binding-row";
      for (const char* simplex : {"highs", "beers-lp"}) {
        for (const char* presolve : {"off", "on"}) {
          Highs highs;
          highs.setOptionValue("output_flag", false);
          highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
          highs.setOptionValue("mip_feasibility_tolerance", tol);
          highs.setOptionValue("presolve", std::string(presolve));
          pass_lp(highs, lp);
          highs.run();
          const double obj = highs.getInfo().objective_function_value;
          std::printf("%s %s presolve %s: %s, objective %.12g\n", name.c_str(),
                      simplex, presolve,
                      highs.modelStatusToString(highs.getModelStatus()).c_str(),
                      obj);
          beers_test::check(
              highs.getModelStatus() == HighsModelStatus::kOptimal &&
                  (std::fabs(obj - 1) < 1e-8 ||
                   std::fabs(obj - (2 - 0.5 * tol)) < 1e-8),
              name + " with " + simplex + ", presolve " + presolve);
          highs.resetGlobalScheduler(true);
        }
      }
    }
  }

  // #3786: relaxing the bound of a column singleton left the implied bounds
  // of the other columns of its row, derived with the old bound, in place
  // (HiGHS issue 3618, model from the discussion in HiGHS #3772). Presolve
  // relaxes the bound of s (lower or upper, positive or negative coefficient
  // over the eight sign variants of s, x and r), which makes the implied
  // bound of x derived from r invalid. The optimum is 0.1 in every variant
  // (s = +-1, x = +-3, y = 2, w = 1), with presolve on and off.
  //   min 2 s - x + 0.5 y + 0.1 w
  //   r: 5 <= s + x + w <= 5 + 5e-8
  //   q: x - y <= 1
  //   1 <= s <= 10, x <= 3, y >= 0, 1 <= w <= 1 + 5e-8
  {
    const double range = 5e-8;
    for (int signS : {1, -1}) {
      for (int signX : {1, -1}) {
        for (int signR : {1, -1}) {
          HighsLp lp;
          lp.num_col_ = 4;
          lp.num_row_ = 2;
          lp.col_cost_ = {2.0 * signS, -1.0 * signX, 0.5, 0.1};
          lp.col_lower_ = {signS == 1 ? 1.0 : -10.0, signX == 1 ? -kInf : -3.0,
                           0.0, 1.0};
          lp.col_upper_ = {signS == 1 ? 10.0 : -1.0, signX == 1 ? 3.0 : kInf,
                           kInf, 1 + range};
          lp.row_lower_ = {signR == 1 ? 5.0 : -5.0 - range, -kInf};
          lp.row_upper_ = {signR == 1 ? 5.0 + range : -5.0, 1.0};
          lp.a_matrix_.format_ = MatrixFormat::kColwise;
          lp.a_matrix_.start_ = {0, 1, 3, 4, 5};
          lp.a_matrix_.index_ = {0, 0, 1, 1, 0};
          lp.a_matrix_.value_ = {static_cast<double>(signS * signR),
                                 static_cast<double>(signX * signR),
                                 static_cast<double>(signX), -1.0,
                                 static_cast<double>(signR)};
          const std::string name =
              "stale-implied-col-bounds " + std::to_string(signS) + " " +
              std::to_string(signX) + " " + std::to_string(signR);
          for (const char* simplex : {"highs", "beers-lp"}) {
            for (const char* presolve : {"off", "on"}) {
              Highs h;
              h.setOptionValue("output_flag", false);
              h.setOptionValue("bilevel_simplex_solver", std::string(simplex));
              h.setOptionValue("presolve", std::string(presolve));
              pass_lp(h, lp);
              h.run();
              const double obj = h.getInfo().objective_function_value;
              std::printf("%s %s presolve %s: %s, objective %.12g\n",
                          name.c_str(), simplex, presolve,
                          h.modelStatusToString(h.getModelStatus()).c_str(),
                          obj);
              beers_test::check(
                  h.getModelStatus() == HighsModelStatus::kOptimal &&
                      std::fabs(obj - 0.1) <= 1e-6,
                  name + " with " + simplex + ", presolve " + presolve);
              h.resetGlobalScheduler(true);
            }
          }
        }
      }
    }
  }

  // #3248: after postsolve of a maximisation LP the row duals kept the
  // minimisation sign. A redundant row forces postsolve; the duals of the
  // original rows must not change.
  {
    HighsLp lp;
    lp.model_name_ = "blending";
    lp.num_col_ = 2;
    lp.num_row_ = 2;
    lp.col_cost_ = {8, 10};
    lp.col_lower_ = {0, 0};
    lp.col_upper_ = {kInf, kInf};
    lp.row_lower_ = {-kInf, -kInf};
    lp.row_upper_ = {120, 210};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_ = {0, 2, 4};
    lp.a_matrix_.index_ = {0, 1, 0, 1};
    lp.a_matrix_.value_ = {0.3, 0.7, 0.5, 0.5};
    lp.sense_ = ObjSense::kMaximize;
    Highs h;
    h.setOptionValue("output_flag", false);
    pass_lp(h, lp);
    h.setOptionValue("solver", "ipm");
    h.setOptionValue("run_crossover", "off");
    h.run();
    const double objective = h.getObjectiveValue();
    const HighsSolution solution = h.getSolution();
    std::vector<HighsInt> index = {0, 1};
    std::vector<double> value = {1, 1};
    h.addRow(-kInf, 1000, 2, index.data(), value.data());
    h.clearSolver();
    h.run();
    bool ok = h.getModelStatus() == HighsModelStatus::kOptimal &&
              beers_test::near(objective, h.getObjectiveValue(), 1e-6);
    for (HighsInt i = 0; i < lp.num_col_; i++) {
      std::printf("max-lp-dual-postsolve col %d dual %g -> %g\n", int(i),
                  solution.col_dual[i], h.getSolution().col_dual[i]);
      ok = ok && beers_test::near(solution.col_dual[i],
                                  h.getSolution().col_dual[i], 1e-6);
    }
    for (HighsInt i = 0; i < lp.num_row_; i++) {
      std::printf("max-lp-dual-postsolve row %d dual %g -> %g\n", int(i),
                  solution.row_dual[i], h.getSolution().row_dual[i]);
      ok = ok && beers_test::near(solution.row_dual[i],
                                  h.getSolution().row_dual[i], 1e-6);
    }
    beers_test::check(ok, "max-lp-dual-postsolve keeps the duals");
    h.resetGlobalScheduler(true);
  }

  // #3313: postsolve of a removed duplicate row divided the dual by the row
  // scale and could put the row at the wrong bound; with IPM and crossover
  // and then without, all four bound and sign variants must solve.
  {
    HighsLp lp;
    lp.num_col_ = 3;
    lp.num_row_ = 2;
    lp.col_cost_ = {2, -1, 1};
    lp.col_lower_ = {0, 0, 0};
    lp.col_upper_ = {kInf, 2, kInf};
    lp.a_matrix_.start_ = {0, 2, 4, 6};
    lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
    lp.row_lower_ = {-kInf, -4};
    lp.row_upper_ = {0, 0};
    for (int bound_flip = 0; bound_flip < 2; bound_flip++) {
      lp.a_matrix_.value_ = {1, -4, -1, 4, 3, -12};
      for (int lhs_flip = 0; lhs_flip < 2; lhs_flip++) {
        for (const char* crossover : {"on", "off"}) {
          Highs h;
          h.setOptionValue("output_flag", false);
          h.setOptionValue("solver", "ipm");
          h.setOptionValue("run_crossover", std::string(crossover));
          pass_lp(h, lp);
          const HighsStatus run_status = h.run();
          std::printf("test-duplicate-row flip %d %d crossover %s: %s\n",
                      bound_flip, lhs_flip, crossover,
                      h.modelStatusToString(h.getModelStatus()).c_str());
          beers_test::check(
              run_status == HighsStatus::kOk &&
                  h.getModelStatus() == HighsModelStatus::kOptimal,
              "test-duplicate-row variant " + std::to_string(bound_flip) +
                  std::to_string(lhs_flip) + " crossover " + crossover);
          h.resetGlobalScheduler(true);
        }
        lp.a_matrix_.value_ = {-1, 4, 1, -4, -3, 12};
      }
      lp.row_lower_ = {0, 0};
      lp.row_upper_ = {kInf, 4};
    }
  }

  return beers_test::failures ? 1 : 0;
}
