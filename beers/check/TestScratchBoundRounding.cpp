// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The rounding errors of the scratch bounds
// (Presolver::complScratchFbbtRounds).
//
// Every scratch bound and row activity comes with the error rounding can have
// added.  The test computes the same rounds in HighsCDouble, whose relative
// error of about 1e-30 counts as none here, and asks that no reference value
// lies outside the band [lb - lbErr, ub + ubErr].  The reference starts from
// column bounds that are off by almost the four roundings the solver assumes
// in a bound it is given, and takes every residual from the current bounds, so
// its bounds are the strongest valid ones.
//
// The systems are small, random and fixed by the seed: in each of them one
// part of the error decides, and a system is only a test of that part if the
// bounds without their errors are wrong in some of them.  The counts at the
// end check this.

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "beers/lp_data/BeersOptions.h"
#include "beers/lp_data/HighsLp.h"
#include "beers/presolve/Presolver.h"
#include "util/HighsCDouble.h"
#include "TestUtil.hpp"

namespace {

const double kInf = kHighsInf;
const double kUnit = std::numeric_limits<double>::epsilon() / 2;

struct Entry {
  HighsInt col;
  double value;
};

struct Row {
  std::vector<Entry> entries;
  double lower, upper;
};

struct System {
  std::vector<double> lower, upper;
  std::vector<bool> integer;
  std::vector<Row> rows;
};

// The standard distributions differ between libraries; these do not.
class Random {
 public:
  explicit Random(uint32_t seed) : engine_(seed) {}
  int below(int n) { return int(engine_() % uint32_t(n)); }
  double unit() { return engine_() / 4294967296.0; }
  bool chance(double p) { return unit() < p; }
  double sign() { return below(2) ? 1.0 : -1.0; }
  // A value with all its digits and a magnitude between 10^low and 10^high.
  double magnitude(int low, int high) {
    double value = 1.0 + 9.0 * unit();
    for (int e = low + below(high - low + 1); e != 0; e += e < 0 ? 1 : -1)
      value = e < 0 ? value / 10 : value * 10;
    return value;
  }

 private:
  std::mt19937 engine_;
};

HighsLp toLp(const System& system) {
  HighsLp lp;
  lp.num_col_ = HighsInt(system.lower.size());
  lp.num_row_ = HighsInt(system.rows.size());
  lp.col_cost_.assign(lp.num_col_, 0.0);
  lp.col_lower_ = system.lower;
  lp.col_upper_ = system.upper;
  for (const Row& row : system.rows) {
    lp.row_lower_.push_back(row.lower);
    lp.row_upper_.push_back(row.upper);
  }
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0};
  for (HighsInt col = 0; col < lp.num_col_; ++col) {
    for (HighsInt row = 0; row < lp.num_row_; ++row)
      for (const Entry& e : system.rows[row].entries)
        if (e.col == col) {
          lp.a_matrix_.index_.push_back(row);
          lp.a_matrix_.value_.push_back(e.value);
        }
    lp.a_matrix_.start_.push_back(HighsInt(lp.a_matrix_.index_.size()));
  }
  return lp;
}

// A bound or an activity of the reference; `value` counts if it is finite.
struct Exact {
  bool finite = false;
  HighsCDouble value = 0.0;
};

double gap(const HighsCDouble& a, const HighsCDouble& b) {
  return double(a - b);
}

struct Reference {
  std::vector<Exact> lower, upper;

  Reference(const System& system, double shift) {
    for (size_t col = 0; col < system.lower.size(); ++col) {
      const double s = system.integer[col] ? 0.0 : shift;
      lower.push_back(start(system.lower[col], -s));
      upper.push_back(start(system.upper[col], s));
    }
  }

  static Exact start(double bound, double shift) {
    Exact e;
    e.finite = std::fabs(bound) < kInf;
    if (e.finite)
      e.value = HighsCDouble(bound) + HighsCDouble(std::fabs(bound)) * shift;
    return e;
  }

  // The least (or largest) activity of the row without column `skip`.
  Exact activity(const Row& row, bool least, HighsInt skip = -1) const {
    Exact sum;
    sum.finite = true;
    for (const Entry& e : row.entries) {
      if (e.col == skip) continue;
      const Exact& bound =
          (e.value > 0) == least ? lower[e.col] : upper[e.col];
      if (!bound.finite) return Exact();
      sum.value += bound.value * e.value;
    }
    return sum;
  }

  void tighten(const System& system, const Row& row) {
    for (const Entry& e : row.entries)
      for (const bool fromUpper : {true, false}) {
        const double side = fromUpper ? row.upper : row.lower;
        if (std::fabs(side) == kInf) continue;
        const Exact rest = activity(row, fromUpper, e.col);
        if (!rest.finite) continue;
        Exact bound;
        bound.finite = true;
        bound.value = (HighsCDouble(side) - rest.value) / e.value;
        const bool isUpper = fromUpper == (e.value > 0);
        if (system.integer[e.col])
          bound.value = isUpper ? floor(bound.value) : ceil(bound.value);
        Exact& current = isUpper ? upper[e.col] : lower[e.col];
        const double gain = isUpper ? gap(current.value, bound.value)
                                    : gap(bound.value, current.value);
        if (!current.finite || gain > 0) current = bound;
      }
  }
};

struct Tally {
  int needed = 0;   // the value without its error is wrong
  int outside = 0;  // the value is wrong by more than its error
};

struct Tallies {
  Tally lower, upper, least, largest, integer;
  int integerWithError = 0;
};

// `excess`: by how much the computed value cuts off the reference.
void count(Tally& tally, double excess, double error) {
  if (excess > 0) ++tally.needed;
  // the reference has an error too, far below the last place of the band
  if (excess > error * (1 + 1e-9)) ++tally.outside;
}

void compare(const System& system, HighsInt rounds, double shift,
             Tallies& tallies) {
  HighsLp lp = toLp(system);
  BeersOptions options;
  options.output_flag = false;
  options.primal_feasibility_tolerance = 1e-6;
  presolve::Presolver presolve;
  if (!presolve.okSetInput(lp, options, -1)) {
    beers_test::check(false, "okSetInput");
    return;
  }
  // set afterwards: without a MIP the input counts as continuous
  for (HighsInt col = 0; col < lp.num_col_; ++col)
    if (system.integer[col]) lp.integrality_[col] = HighsVarType::kInteger;
  presolve::ComplScratchBounds scratch;
  presolve.complScratchFbbtRounds(scratch, rounds, nullptr);

  Reference exact(system, shift);
  for (HighsInt round = 0; round < rounds; ++round)
    for (const Row& row : system.rows) exact.tighten(system, row);

  for (HighsInt col = 0; col < lp.num_col_; ++col) {
    // a side that only the reference bounds is no claim of the solver
    const bool integer = system.integer[col];
    if (scratch.lb[col] > -kInf) {
      const double excess =
          exact.lower[col].finite
              ? gap(scratch.lb[col], exact.lower[col].value)
              : kInf;
      count(integer ? tallies.integer : tallies.lower, excess,
            scratch.lbErr[col]);
      if (integer && scratch.lb[col] != system.lower[col] &&
          scratch.lbErr[col] != 0)
        ++tallies.integerWithError;
    }
    if (scratch.ub[col] < kInf) {
      const double excess =
          exact.upper[col].finite
              ? gap(exact.upper[col].value, scratch.ub[col])
              : kInf;
      count(integer ? tallies.integer : tallies.upper, excess,
            scratch.ubErr[col]);
      if (integer && scratch.ub[col] != system.upper[col] &&
          scratch.ubErr[col] != 0)
        ++tallies.integerWithError;
    }
  }
  for (HighsInt row = 0; row < lp.num_row_; ++row) {
    if (scratch.nInfLo[row] == 0) {
      const Exact least = exact.activity(system.rows[row], true);
      count(tallies.least,
            least.finite ? gap(scratch.actLo[row], least.value) : kInf,
            scratch.actLoErr[row]);
    }
    if (scratch.nInfHi[row] == 0) {
      const Exact largest = exact.activity(system.rows[row], false);
      count(tallies.largest,
            largest.finite ? gap(largest.value, scratch.actHi[row]) : kInf,
            scratch.actHiErr[row]);
    }
  }
}

// A side near the activity of a point, so that terms cancel.
void close(Random& random, Row& row, double activity) {
  switch (random.below(3)) {
    case 0:
      row.lower = row.upper = activity;
      break;
    case 1:
      row.lower = -kInf;
      row.upper = activity;
      break;
    default:
      row.lower = activity;
      row.upper = kInf;
  }
}

// Several rows over few columns: sums of many terms, and errors that pass from
// one bound to the next.
System chained(Random& random) {
  System s;
  const int cols = 2 + random.below(6);
  std::vector<double> point;
  for (int col = 0; col < cols; ++col) {
    const double lower =
        random.chance(0.5) ? 0.0
                           : random.sign() * random.magnitude(-2, 3);
    s.lower.push_back(random.chance(0.1) ? -kInf : lower);
    s.upper.push_back(random.chance(0.4) ? kInf
                                         : lower + random.magnitude(-2, 3));
    s.integer.push_back(false);
    point.push_back(lower);
  }
  const int rows = 1 + random.below(4);
  for (int r = 0; r < rows; ++r) {
    Row row;
    double activity = 0;
    for (int col = 0; col < cols; ++col) {
      if (random.chance(0.3)) continue;
      const double value = random.sign() * random.magnitude(-8, 3);
      row.entries.push_back({col, value});
      activity += value * point[col];
    }
    if (row.entries.empty()) continue;
    close(random, row, activity);
    s.rows.push_back(row);
  }
  return s;
}

// One row whose side is far larger than its other term: the difference and the
// quotient are all the rounding there is.
System largeSide(Random& random) {
  System s;
  const double other = random.magnitude(-3, -3);
  s.lower = {-kInf, other};
  s.upper = {kInf, other};
  s.integer = {false, false};
  Row row;
  row.entries = {{0, random.sign() * random.magnitude(-8, 0)}, {1, 1.0}};
  close(random, row, random.sign() * random.magnitude(2, 2));
  s.rows.push_back(row);
  return s;
}

// An integer column with a small coefficient next to large terms that cancel:
// the bound of the column is near an integer, and its error is above the
// feasibility tolerance.
System integerBound(Random& random) {
  System s;
  const double small = random.sign() * random.magnitude(-8, -7);
  const int point = random.below(9) - 4;
  s.lower = {-10};
  s.upper = {10};
  s.integer = {true};
  Row row;
  row.entries = {{0, small}};
  HighsCDouble activity = HighsCDouble(small) * double(point);
  for (int col = 1; col <= 3; ++col) {
    const double fixed = random.sign() * random.magnitude(1, 2);
    const double value = random.sign() * random.magnitude(0, 0);
    s.lower.push_back(fixed);
    s.upper.push_back(fixed);
    s.integer.push_back(false);
    row.entries.push_back({HighsInt(col), value});
    activity += HighsCDouble(fixed) * value;
  }
  close(random, row, double(activity));
  s.rows.push_back(row);
  return s;
}

void report(const char* family, const char* what, const Tally& tally) {
  std::printf("%-14s %-16s needs its error %6d times, is outside %d times\n",
              family, what, tally.needed, tally.outside);
  const std::string name = std::string(family) + ", " + what;
  beers_test::check(tally.outside == 0, name + ": inside the band");
}

void needed(const char* family, const char* what, const Tally& tally) {
  report(family, what, tally);
  beers_test::check(tally.needed >= 100, std::string(family) + ", " + what +
                                             ": the error decides");
}

// The row of synth_dual_rounding: 5e-8 lambda + mu = 300 with mu <= 300 leaves
// lambda >= 0, and the error covers the last place of 300 over 5e-8 without
// growing far beyond it.
void sizeOfTheError() {
  System s;
  s.lower = {0, 0};
  s.upper = {kInf, 300};
  s.integer = {false, false};
  s.rows.push_back({{{0, 5e-8}, {1, 1.0}}, 300, 300});
  HighsLp lp = toLp(s);
  BeersOptions options;
  options.output_flag = false;
  presolve::Presolver presolve;
  beers_test::check(presolve.okSetInput(lp, options, -1), "okSetInput");
  presolve::ComplScratchBounds scratch;
  presolve.complScratchFbbtRounds(scratch, 1, nullptr);
  const double place = 300 * kUnit / 5e-8;
  beers_test::check(scratch.ub[0] == 300 / 5e-8, "the bound of the dual");
  beers_test::check(scratch.ubErr[0] >= place, "at least one last place");
  beers_test::check(scratch.ubErr[0] <= 50 * place, "not far above it");
}

}  // namespace

int main() {
  const int kSystems = 20000;
  {
    Random random(1);
    Tallies t;
    for (int i = 0; i < kSystems; ++i)
      compare(chained(random), 1 + i % 3, 3.9 * kUnit, t);
    needed("chained", "lower bound", t.lower);
    needed("chained", "upper bound", t.upper);
    needed("chained", "least activity", t.least);
    needed("chained", "largest activity", t.largest);
  }
  {
    // exact column bounds, so that no slack is left from their error
    Random random(2);
    Tallies t;
    for (int i = 0; i < kSystems; ++i)
      compare(largeSide(random), 1, 0.0, t);
    needed("large side", "lower bound", t.lower);
    needed("large side", "upper bound", t.upper);
  }
  {
    Random random(3);
    Tallies t;
    for (int i = 0; i < kSystems; ++i)
      compare(integerBound(random), 1, 3.9 * kUnit, t);
    // the error enters the rounding to an integer, so none is left over
    report("integer", "bound", t.integer);
    beers_test::check(t.integerWithError == 0,
                      "a bound rounded to an integer is exact");
  }
  sizeOfTheError();
  return beers_test::failures == 0 ? 0 : 1;
}
