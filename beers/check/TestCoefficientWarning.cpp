// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The warning about coefficients that magnify the feasibility tolerance
// (InstanceData::CoefficientRisk): which data it names, at which size it
// starts, and that a solve writes it once into the run log.
//
// The model: leader column x (binary) and column v, follower columns y and w,
//   big    M x + s y      <= M + 1
//   own    r w - v        <= 1
// with the follower maximizing d y + w.
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "TestUtil.hpp"
#include "beers/core/kkt_reformulation.h"
#include "beers/core/solver.h"
#include "beers/data/instance_loader.h"
#include "beers/util/log_layout.hpp"

namespace {
using beers_test::check;

const double kInf = std::numeric_limits<double>::infinity();

struct Data {
  double big = 1.0;         // M, on x in row "big"
  double small = 1.0;       // s, on y in row "big"
  double own_w = 1.0;       // r, on w in row "own"
  double own_v = -1.0;      // on v in row "own"
  double cost_y = 1.0;      // d
  double y_upper = 5.0;
  double x_lower = 0.0;
};

beers::util::InstanceData load(const Data& d) {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 2;
  lp.col_names_ = {"x", "v", "y", "w"};
  lp.row_names_ = {"big", "own"};
  lp.col_cost_ = {-1.0, 0.0, 1.0, 0.0};
  lp.col_lower_ = {d.x_lower, 0.0, 0.0, 0.0};
  lp.col_upper_ = {1.0, 1.0, d.y_upper, 5.0};
  lp.row_lower_ = {-kInf, -kInf};
  lp.row_upper_ = {d.big + 1.0, 1.0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 1, 2, 3, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {d.big, d.own_v, d.small, d.own_w};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kContinuous};
  beers::util::InstanceLoader loader(lp, {2, 3}, {d.cost_y, 1.0}, -1, {0, 1});
  return loader.get_instance_data();
}

std::string warning(const Data& d, const double tolerance = 1e-6) {
  return load(d).coefficient_risk.warning(tolerance);
}

bool has(const std::string& text, const std::string& part) {
  return text.find(part) != std::string::npos;
}

int count(const std::string& text, const std::string& part) {
  int n = 0;
  for (std::size_t at = text.find(part); at != std::string::npos;
       at = text.find(part, at + 1))
    ++n;
  return n;
}

void rows() {
  Data d;
  check(warning(d).empty(), "coefficients of 1: no warning");
  d.big = 9e5;
  check(warning(d).empty(), "ratio 9e5: no warning");
  d.big = 1e6;
  const std::string text = warning(d);
  check(has(text, "Row big ") && has(text, "1e+06 of x ") &&
            has(text, " 1 of y:") && has(text, "moves y by 1,"),
        "ratio 1e6: the row, both columns and the movement are named");
  check(has(text, "mip_feasibility_tolerance to 1e-07"),
        "the tolerance that leaves a tenth of the movement is offered");
  check(count(text, "\n") == 3, "two lines and an empty one");
  check(warning(d, 1e-7).empty(), "ratio 1e6 at the tolerance 1e-7: none");
  d.big = 999999;
  check(has(warning(d), "mip_feasibility_tolerance to 1e-07"),
        "ratio 999999: as 1e6");
  d.big = 1e10;
  check(has(warning(d), "mip_feasibility_tolerance to 1e-09"),
        "no smaller tolerance than 1e-9 is offered");
  check(!warning(d, 1e-9).empty(), "ratio 1e10 at the tolerance 1e-9: warns");
  check(!has(warning(d, 1e-9), "mip_feasibility_tolerance"),
        "no smaller tolerance to offer at 1e-9");

  d.big = -1e7;
  check(has(warning(d), "Row big "), "the sign does not matter");
  d.x_lower = 1.0;
  check(warning(d).empty(), "a fixed column carries no error");

  // The largest and the smallest entry of the model are 1e7 apart, those of
  // each row 1e1 and 1e3.
  d = Data();
  d.big = 1e4;
  d.small = 10.0;
  d.own_v = -1e-2;
  d.own_w = 1e-3;
  check(warning(d).empty(), "ordinary rows in different units: no warning");
}

// x <= M z with x in [0, M]: M is the size of x, not an artificial bound.
void boxes() {
  Data d;
  d.big = 1e6;
  d.y_upper = 1e6;
  check(warning(d).empty(), "a big-M of the size of the column's box");
  d.big = 1e8;
  check(!warning(d).empty(), "a big-M a hundred times the box");
  d.big = 1e6;
  d.y_upper = kInf;
  check(!warning(d).empty(), "no box: one unit counts");
}

void smallData() {
  Data d;
  d.own_w = 1e-7;
  d.own_v = -2e-7;
  const std::string row = warning(d);
  check(has(row, "Row own has coefficient 2e-07 of v next to 1e-07 of w") &&
            has(row, "moves w by 10,") && has(row, "Multiply the row"),
        "a row in small units");
  d.own_v = -1.0;
  const std::string units = warning(d);
  check(has(units, "1 of v next to 1e-07 of w:") &&
            has(units, "Change the units of w"),
        "one small coefficient in an ordinary row");
  d = Data();
  d.cost_y = 1e-7;
  const std::string cost = warning(d);
  check(has(cost, "follower objective coefficient 1e-07 of y ") &&
            has(cost, "Multiply the follower objective"),
        "a follower objective coefficient below the tolerance");
  d.cost_y = 0.0;
  check(warning(d).empty(), "a zero follower objective coefficient");
}

std::string solveLog(const Data& d) {
  std::ostringstream log;
  beers::util::set_log_stream(&log);
  {
    beers::core::KktReformulation problem(
        load(d), beers::core::RelaxationMode::MIP_LP);
    beers::core::Solver solver(problem);
    beers::core::Solver::Options options;
    beers_test::set_option(options, "threads", 1);
    beers_test::set_option(options, "log_to_console", false);
    solver.solve(options);
    check(solver.status() == beers::core::StatusCode::OPTIMAL, "optimal");
  }
  beers::util::set_log_stream(nullptr);
  return log.str();
}

void solves() {
  Data d;
  check(count(solveLog(d), "WARNING") == 0, "a solve without the warning");
  d.big = 1e7;
  check(count(solveLog(d), "WARNING: Row big ") == 1,
        "a solve writes the warning once");
}
}  // namespace

int main() {
  rows();
  boxes();
  smallData();
  solves();
  return beers_test::failures == 0 ? 0 : 1;
}
