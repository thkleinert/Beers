// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The warning about coefficients that magnify the feasibility tolerance
// (InstanceData::CoefficientRisk): which data it names, at which size it
// starts, what it advises, that a solve writes it once into the run log at
// the solve's own tolerance, and that an ignored coefficient leaves the model.
//
// The model: leader column x (binary) and column v, follower columns y and w,
//   big    M x + s y      <= max(M, 0) + 1
//   own    r w - v        <= 1
// with the follower maximizing d y + e w.
#include <algorithm>
#include <fstream>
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
  double big_side = -1.0;   // right-hand side of row "big", if not negative
  double small = 1.0;       // s, on y in row "big"
  double own_w = 1.0;       // r, on w in row "own"
  double own_v = -1.0;      // on v in row "own"
  double cost_y = 1.0;      // d
  double cost_w = 1.0;      // e
  double y_upper = 5.0;
  double y_lower = 0.0;
  double x_lower = 0.0;
  bool y_integer = false;
  bool names = true;
};

beers::util::InstanceData load(const Data& d) {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 2;
  lp.col_names_ = {"x", "v", "y", "w"};
  if (d.names) lp.row_names_ = {"big", "own"};
  lp.col_cost_ = {-1.0, 0.0, 1.0, 0.0};
  lp.col_lower_ = {d.x_lower, 0.0, d.y_lower, 0.0};
  lp.col_upper_ = {1.0, 1.0, d.y_upper, 5.0};
  lp.row_lower_ = {-kInf, -kInf};
  lp.row_upper_ = {
      d.big_side < 0.0 ? std::max(d.big, 0.0) + 1.0 : d.big_side, 1.0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 1, 2, 3, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {d.big, d.own_v, d.small, d.own_w};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous,
                     d.y_integer ? HighsVarType::kInteger
                                 : HighsVarType::kContinuous,
                     HighsVarType::kContinuous};
  beers::util::InstanceLoader loader(lp, {2, 3}, {d.cost_y, d.cost_w}, -1,
                                   {0, 1});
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
            has(text, " 1 of y:") && has(text, "can move y by 1,"),
        "ratio 1e6: the row, both columns and the movement are named");
  check(has(text, "mip_feasibility_tolerance to 1e-07"),
        "the tolerance that leaves a tenth of the movement is offered");
  check(has(text, "can then end Unknown"), "and what it can cost");
  check(count(text, "\n") == 3, "two lines and an empty one");
  check(has(text, "Tighten the coefficient of x if it is a big-M, change the "
                  "units of y, or set"),
        "the advice for a big-M");
  check(warning(d, 1e-7).empty(), "ratio 1e6 at the tolerance 1e-7: none");
  d.big = 999999;
  check(has(warning(d), "coefficient 999999 of x") &&
            has(warning(d), "mip_feasibility_tolerance to 1e-07"),
        "ratio 999999: as 1e6, but printed as it is");
  d.big = 1e10;
  check(has(warning(d), "mip_feasibility_tolerance to 1e-09"),
        "no smaller tolerance than 1e-9 is offered");
  check(has(warning(d), "(y can still move by 5; "),
        "what is left at 1e-9 is stated");
  check(has(warning(d), "can move y by 5,"),
        "the movement stops at the box of y");
  d.y_integer = true;
  check(!has(warning(d), "units"), "an integer column keeps its units");
  d.y_integer = false;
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

// The movement that counts is measured on the range of y: its box, or what
// the rows leave of it.
void ranges() {
  Data d;
  d.big = -1e6;  // y <= 1e6 x + ...
  d.y_upper = 1e6;
  check(warning(d).empty(), "a big-M of the size of the column's box");
  d.y_upper = kInf;
  check(warning(d).empty(), "no box: the row implies the range 1e6");
  d.y_lower = -kInf;
  check(!warning(d).empty(), "an unknown range: one unit counts");
  // A movement of 300 against 1e-4 of a range of 5e6, that is 500.
  d = Data();
  d.big = -3e8;
  d.y_upper = 5e6;
  check(warning(d).empty(), "less than 1e-4 of the range");
  d.y_upper = 2e6;
  check(has(warning(d), "can move y by 300,"), "more than 1e-4 of the range");
  // 1e6 x + y <= 5 leaves y the range 5, whatever its box says.
  d = Data();
  d.big = 1e6;
  d.big_side = 5.0;
  d.y_upper = 1e12;
  check(!warning(d).empty(), "a wide box that the row does not leave");
}

void smallData() {
  Data d;
  d.own_w = 1e-7;
  d.own_v = -2e-7;
  const std::string row = warning(d);
  check(has(row, "Row own has coefficient 2e-07 of v next to 1e-07 of w") &&
            has(row, "can move w by 5,") && has(row, "Multiply the row"),
        "a row in small units");
  // Next to an ordinary coefficient: 5e-7 at most is no reason, 5e-6 is.
  d.own_v = -1.0;
  check(warning(d).empty(), "a term worth less than the tolerance");
  check(warning(d, 1e-7).empty() && warning(d, 1e-9).empty(),
        "nor does it count at a smaller one");
  d.big = 1e6;
  d.own_w = 1e-8;
  check(has(warning(d), "Row big has coefficient 1e+06 of x next to 1 of y"),
        "such a term hides no big-M");
  d.big = 1.0;
  d.own_w = 1e-6;
  const std::string units = warning(d);
  check(has(units, "1 of v next to 1e-06 of w:") &&
            has(units, "Change the units of w, or set"),
        "a small coefficient that is worth more");
  d = Data();
  d.cost_y = 1e-7;
  const std::string cost = warning(d);
  check(has(cost, "follower objective coefficient 1e-07 of y ") &&
            has(cost, "Multiply the follower objective"),
        "a follower objective coefficient below the tolerance");
  d.y_lower = d.y_upper;
  check(warning(d).empty(), "the cost of a fixed follower column");
  d.y_lower = 0.0;
  d.cost_y = 0.0;
  check(warning(d).empty(), "a zero follower objective coefficient");
}

// A factor of 1000 or less is never reported.  Where the coefficients alone
// show that there is no larger one, the load records nothing.
void harmless() {
  const auto silent = [](const Data& d) {
    return warning(d, 1e-2).empty() && warning(d, 1.0).empty() &&
           warning(d, kInf).empty();
  };
  const auto judged = [](const Data& d) {
    return load(d).coefficient_risk.amplification > 0.0;
  };
  Data d;
  d.big = 1000.0;
  check(silent(d) && !judged(d), "ratio 1000: no warning at any tolerance");
  d.big = 1001.0;
  check(has(warning(d, 1e-2), "Row big has coefficient 1001 of x"),
        "ratio 1001: a warning at the tolerance 1e-2");
  d.x_lower = 1.0;
  check(silent(d) && judged(d), "nor is a small factor that the ranges leave");
  d = Data();
  d.own_w = 1e-3;
  check(silent(d) && !judged(d), "1 next to 1e-3");
  d.own_w = d.own_v = 9e-4;
  check(has(warning(d, 1e-2), "Row own "),
        "equal coefficients of 9e-4: an error in the row itself counts");
  d = Data();
  d.cost_y = 1e-3;
  check(silent(d) && !judged(d), "a follower cost of 1e-3");
  d.cost_y = -9e-4;
  check(has(warning(d, 1e-2), "follower objective coefficient 0.0009 of y"),
        "one of 9e-4");
  d.y_lower = d.y_upper;
  check(silent(d) && !judged(d), "one of 9e-4 on a fixed column");
  d = Data();
  d.cost_y = 0.0;
  check(silent(d) && !judged(d), "a follower cost of zero");
  d = Data();
  d.cost_w = 1e-7;
  check(has(warning(d), "follower objective coefficient 1e-07 of w"),
        "the cost of the second follower column");
}

// A model given in memory needs no row names.
void unnamed() {
  Data d;
  d.names = false;
  check(warning(d).empty(), "loads without row names");
  d.big = 1e7;
  check(has(warning(d), "Row [index 0] has coefficient 1e+07 of x"),
        "a row without a name is given by its index");
}

// Rows of a file:  r1: big x + tiny y + z <= 6,   r2: y <= y_upper;  y_upper
// is also the box of y, unless y_box is given.
beers::util::InstanceData loadFile(const std::string& stem,
                                   const std::string& big,
                                   const std::string& tiny,
                                   const std::string& y_upper,
                                   const std::string& y_box = "") {
  std::ofstream(stem + ".mps")
      << "NAME t\nROWS\n N obj\n L r1\n L r2\nCOLUMNS\n"
      << "    x obj 1\n    x r1 " << big << "\n    y r1 " << tiny
      << "\n    y r2 1\n    z r1 1\nRHS\n    rhs r1 6\n    rhs r2 "
      << y_upper << "\nBOUNDS\n UP bnd x 1\n UP bnd y "
      << (y_box.empty() ? y_upper : y_box)
      << "\n UP bnd z 5\nENDATA\n";
  std::ofstream(stem + ".aux")
      << "@NUMVARS\n2\n@NUMCONSTRS\n2\n@VARSBEGIN\ny -1\nz -1\n@VARSEND\n"
      << "@CONSTRSBEGIN\nr1\nr2\n@CONSTRSEND\n@NAME\nt\n@MPS\nt.mps\n";
  beers::util::InstanceLoader loader(stem + ".mps", stem + ".aux");
  return loader.get_instance_data();
}

// The row  tiny y <= x  with x binary or continuous, y in [0, 40], read from a
// file.
std::string tiedWarning(const std::string& stem, const std::string& tiny,
                        const bool binary) {
  std::ofstream(stem + ".mps")
      << "NAME t\nROWS\n N obj\n L r1\n L r2\nCOLUMNS\n"
      << (binary ? "    M1 'MARKER' 'INTORG'\n" : "")
      << "    x obj 1\n    x r1 -1\n    x r2 1\n"
      << (binary ? "    M2 'MARKER' 'INTEND'\n" : "") << "    y r1 " << tiny
      << "\n    y r2 1\nRHS\n    rhs r2 50\nBOUNDS\n UP bnd x 1\n"
      << " UP bnd y 40\nENDATA\n";
  std::ofstream(stem + ".aux")
      << "@NUMVARS\n1\n@NUMCONSTRS\n2\n@VARSBEGIN\ny -1\n@VARSEND\n"
      << "@CONSTRSBEGIN\nr1\nr2\n@CONSTRSEND\n@NAME\nt\n@MPS\nt.mps\n";
  beers::util::InstanceLoader loader(stem + ".mps", stem + ".aux");
  return loader.get_instance_data().coefficient_risk.warning(1e-6);
}

void ignoredTie(const std::string& stem) {
  const std::string tied = tiedWarning(stem, "5e-10", true);
  check(has(tied, "Row r1 has coefficient 5e-10 of y, which is ignored") &&
            has(tied, "nothing ties y to the row any more, so") &&
            !has(tied, "off by"),
        "5e-10 y <= x with binary x: named, without a figure");
  check(tiedWarning(stem, "5e-10", false).empty(),
        "with a continuous x it is worth nothing");
}

void ignored(const std::string& stem) {
  auto text = [&](const char* big, const char* tiny, const char* upper) {
    return loadFile(stem, big, tiny, upper).coefficient_risk.warning(1e-6);
  };
  const auto data = loadFile(stem, "1", "1e-9", "1e10");
  // x is the leader's (C), y and z the follower's (D): r1 keeps z, r2 y.
  check(data.C.num_nonzeros() == 1 && data.D.num_nonzeros() == 2,
        "a coefficient of 1e-9 is not part of the model");
  check(loadFile(stem, "1", "2e-9", "1e10").D.num_nonzeros() == 3,
        "one of 2e-9 is");
  const std::string lost = data.coefficient_risk.warning(1e-6);
  check(has(lost, "Row r1 has coefficient 1e-09 of y, which is ignored "
                  "because it is 1e-09 or less: the row can be off by 10,") &&
            !has(lost, "mip_feasibility_tolerance"),
        "it is named, and no tolerance is offered");
  check(has(text("1", "5e-10", "1e6"), "off by 0.0005,"),
        "one worth more than the tolerance");
  check(text("1", "5e-10", "1e3").empty(), "one worth less than it");
  check(loadFile(stem, "1", "5e-10", "1e3")
            .coefficient_risk.warning(1e-9)
            .empty(),
        "nor does that count at a smaller one");
  check(loadFile(stem, "1", "5e-10", "1e3", "1e10")
            .coefficient_risk.warning(1e-6)
            .empty(),
        "the range the rows leave counts, not the box");
  check(has(text("1e8", "5e-10", "1e6"), "coefficient 1e+08 of x"),
        "a big-M goes first where the loss moves no column that counts");
  check(has(text("1e8", "5e-10", "1e10"), "which is ignored"),
        "the loss does where it moves one");
  // All other coefficients are 1, a factor that is not reported.
  const auto alone = loadFile(stem, "1", "5e-10", "1e6").coefficient_risk;
  check(has(alone.warning(1e-6), "which is ignored") &&
            alone.warning(1.0) == alone.warning(1e-6) &&
            alone.warning(kInf) == alone.warning(1e-6),
        "an ignored coefficient next to harmless ones, at every tolerance");
}

// Columns x (binary), v in [0, 1], y, s and t (continuous); the rows as
// {lower side, coefficients in this order, upper side}.
struct TestRow {
  double lower;
  std::vector<double> coeffs;
  double upper;
};
struct Box {
  double lower;
  double upper;
};

std::string rowWarning(const std::vector<TestRow>& rows, const Box y,
                       const Box s = {0.0, kInf}, const Box t = {0.0, kInf},
                       const double tolerance = 1e-6) {
  HighsLp lp;
  lp.num_col_ = 5;
  lp.num_row_ = static_cast<HighsInt>(rows.size());
  lp.col_names_ = {"x", "v", "y", "s", "t"};
  lp.col_cost_ = {-1.0, 0.0, 1.0, 0.0, 0.0};
  lp.col_lower_ = {0.0, 0.0, y.lower, s.lower, t.lower};
  lp.col_upper_ = {1.0, 1.0, y.upper, s.upper, t.upper};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0};
  for (int col = 0; col < lp.num_col_; ++col) {
    for (std::size_t row = 0; row < rows.size(); ++row)
      if (rows[row].coeffs[col] != 0.0) {
        lp.a_matrix_.index_.push_back(static_cast<HighsInt>(row));
        lp.a_matrix_.value_.push_back(rows[row].coeffs[col]);
      }
    lp.a_matrix_.start_.push_back(
        static_cast<HighsInt>(lp.a_matrix_.index_.size()));
  }
  for (std::size_t row = 0; row < rows.size(); ++row) {
    lp.row_names_.push_back("r" + std::to_string(row));
    lp.row_lower_.push_back(rows[row].lower);
    lp.row_upper_.push_back(rows[row].upper);
  }
  lp.integrality_.assign(5, HighsVarType::kContinuous);
  lp.integrality_[0] = HighsVarType::kInteger;
  beers::util::InstanceLoader loader(lp, {2}, {1.0}, -1, {});
  return loader.get_instance_data().coefficient_risk.warning(tolerance);
}

// A small term counts where nothing else in the row can take up an error.
void smallTerms() {
  const Box y{0.0, 40.0};
  const std::string tied =
      rowWarning({{-kInf, {-1.0, 0.0, 5e-9, 0.0, 0.0}, 0.0}}, y);
  check(has(tied, "1 of x next to 5e-09 of y:") &&
            has(tied, "can move y by 40,"),
        "5e-9 y <= x with binary x");
  check(rowWarning({{-kInf, {-1.5, 0.0, 5e-9, 0.0, 0.0}, 0.0}}, y).empty(),
        "a coefficient of x that is not integral");
  check(rowWarning({{-kInf, {0.0, -1.0, 5e-9, 0.0, 0.0}, 0.0}}, y).empty(),
        "a continuous column in place of x");
  check(rowWarning({{-kInf, {-1.0, 1.0, 5e-9, 0.0, 0.0}, 0.0}}, y).empty(),
        "a continuous column next to x");
}

// The worst row is named wherever it stands.
void worstRow() {
  const Box y{0.0, 40.0};
  const TestRow big{-kInf, {2e6, 1.0, 0.0, 0.0, 0.0}, 2e6};
  const TestRow bigger{-kInf, {5e6, 1.0, 0.0, 0.0, 0.0}, 5e6};
  const TestRow small_units{-kInf, {1e-7, 0.0, 1e-7, 0.0, 0.0}, 1.0};
  check(has(rowWarning({big, bigger}, y), "Row r1 ") &&
            has(rowWarning({bigger, big}, y), "Row r0 "),
        "the larger of two factors, in either order");
  check(has(rowWarning({big, small_units}, y), "Row r1 ") &&
            has(rowWarning({small_units, big}, y), "Row r0 "),
        "a row of equal small coefficients");
}

// The limit of 1000 holds for the factor of an instance judged in full, not
// for the ratio of its coefficients.
void harmlessFactor() {
  // The second row has the ratio 1e5, but s is fixed.
  check(rowWarning({{-kInf, {1000.0, 0.0, 1.0, 0.0, 0.0}, 1000.0},
                    {-kInf, {0.0, 0.0, 0.0, 1e5, 1.0}, 2e5}},
                   {0.0, 5.0}, {1.0, 1.0}, {0.0, 5.0}, 1.0)
            .empty(),
        "a factor of 1000 next to a large coefficient of a fixed column");
  // y moves by 5000 per unit of error, 500 times what counts for its range.
  check(rowWarning({{-kInf, {5000.0, 0.0, -1.0, 0.0, 0.0}, 5000.0}},
                   {0.0, 1e5}, {0.0, kInf}, {0.0, kInf}, 1.0)
            .empty(),
        "a movement of 5000 on a range of 1e5");
}

// The range the rows leave y, seen in whether a factor of 1e7 counts.
void rangePasses() {
  const Box open{0.0, kInf};
  const Box free{-kInf, kInf};
  // T = 1e7 x and T <= 1e7 x as a >= row: the second side of a row.
  check(rowWarning({{0.0, {1e7, 0.0, -1.0, 0.0, 0.0}, 0.0}}, open).empty(),
        "an equality bounds a total from above");
  check(rowWarning({{0.0, {1e7, 0.0, -1.0, 0.0, 0.0}, kInf}}, open).empty(),
        "a >= row does");
  check(rowWarning({{0.0, {1e7, 0.0, 1.0, 0.0, 0.0}, kInf}}, {-kInf, 0.0})
            .empty(),
        "a row bounds y from below");
  // The other rows allow y up to 1e12 only if t is wrongly taken as bounded.
  check(!rowWarning({{-kInf, {1e7, 0.0, -1.0, 0.0, 0.0}, 5.0},
                     {-kInf, {0.0, 0.0, 1.0, 0.0, 1.0}, 1e12}},
                    open, open, free)
             .empty(),
        "no bound from a row with another unbounded column");
  check(!rowWarning({{-kInf, {1e7, 0.0, 1.0, 1.0, 0.0}, 1e12},
                     {-1e12, {1e7, 0.0, 1.0, 1.0, 0.0}, kInf}},
                    free, free)
             .empty(),
        "nor from one with two unbounded columns");
  // y <= 1e7 x, y <= s, s <= t, t <= 20: three passes in this order.
  check(!rowWarning({{-kInf, {-1e7, 0.0, 1.0, 0.0, 0.0}, 0.0},
                     {-kInf, {0.0, 0.0, 1.0, -1.0, 0.0}, 0.0},
                     {-kInf, {0.0, 0.0, 0.0, 1.0, -1.0}, 0.0},
                     {-kInf, {0.0, 0.0, 0.0, 0.0, 1.0}, 20.0}},
                    open)
             .empty(),
        "a bound that follows from three rows");
  // y <= 1e6 x, y <= 200 s, s <= 0.1 with a box of 9000 for s: the first pass
  // cuts s only.
  check(!rowWarning({{-kInf, {-1e6, 0.0, 1.0, 0.0, 0.0}, 0.0},
                     {-kInf, {0.0, 0.0, 1.0, -200.0, 0.0}, 0.0},
                     {-kInf, {0.0, 0.0, 0.0, 1.0, 0.0}, 0.1}},
                    {0.0, 1e6}, {0.0, 9000.0})
             .empty(),
        "a second pass after a cut of a range below 1e4");
  // y >= 0.1 + 0.2 and y <= 0.3 meet up to rounding: y is fixed.
  check(!rowWarning({{-kInf, {-1e7, 0.0, 1.0, 0.0, 0.0}, 0.0},
                     {-kInf, {0.0, 0.0, 1.0, 0.0, 0.0}, 0.3}},
                    {0.1 + 0.2, 1e12})
             .empty(),
        "a bound that misses the opposite one by rounding");
  // y <= 0 and y >= 5 contradict each other: the range stays that of the box.
  check(rowWarning({{-kInf, {-1e7, 0.0, 1.0, 0.0, 0.0}, 0.0},
                    {-kInf, {0.0, 0.0, 1.0, 0.0, 0.0}, 0.0}},
                   {5.0, 1e12})
            .empty(),
        "a bound beyond the opposite one is not used");
  // The factor 1e7 counts for y up to a range of 1.01e5.
  check(!rowWarning({{-kInf, {1e7, 0.0, -1.0, 0.0, 0.0}, 1e7},
                     {-kInf, {0.0, 0.0, 1.0, 0.0, 0.0}, 9e4}},
                    {0.0, 1.2e5})
             .empty(),
        "a row that cuts a quarter of the range");
}

// The warning does not come back at the tolerance it offers, whatever terms
// lie between that tolerance and 1e-6.
void offers() {
  const std::vector<TestRow> rows{
      {-kInf, {0.0, 1.0, 0.0, 2e-7, 0.0}, 1.0},   // worth 4e-6
      {-kInf, {0.0, 1.0, 0.0, 0.0, 2e-9}, 1.0}};  // worth 4e-8
  const Box y{0.0, 5.0};
  const Box wide{0.0, 20.0};
  const std::string text = rowWarning(rows, y, wide, wide);
  check(has(text, "next to 2e-07 of s:") &&
            has(text, "mip_feasibility_tolerance to 1e-08 (the solve"),
        "a tolerance is offered");
  check(rowWarning(rows, y, wide, wide, 1e-8).empty(),
        "no warning at that tolerance");
}

std::string solveLog(const Data& d, const double tolerance = 1e-6) {
  std::ostringstream log;
  beers::util::set_log_stream(&log);
  {
    beers::core::KktReformulation problem(
        load(d), beers::core::RelaxationMode::MIP_LP);
    beers::core::Solver solver(problem);
    beers::core::Solver::Options options;
    beers_test::set_option(options, "threads", 1);
    beers_test::set_option(options, "log_to_console", false);
    beers_test::set_option(options, "mip_feasibility_tolerance", tolerance);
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
  check(count(solveLog(d, 1e-9), "WARNING: Row big ") == 0,
        "the solve's own tolerance counts");
}
}  // namespace

int main(int argc, char** argv) {
  check(argc == 2, "argument: the stem of a scratch file");
  if (argc != 2) return 1;
  rows();
  ranges();
  smallData();
  harmless();
  smallTerms();
  worstRow();
  harmlessFactor();
  rangePasses();
  offers();
  unnamed();
  ignored(argv[1]);
  ignoredTie(argv[1]);
  solves();
  return beers_test::failures == 0 ? 0 : 1;
}
