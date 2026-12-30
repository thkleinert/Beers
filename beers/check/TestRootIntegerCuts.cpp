// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The integer cut phase of the root (bilevel_root_integer_cuts,
// BranchAndBoundData::rootIntegerCutPhase) on random pair models with binary
// columns, called on a root LP set up by hand:
//  - valid: every cut in the pool holds at every point of the model that
//    improves on the incumbent, by one LP per cut, binary assignment and
//    choice of pair sides (a separation round's LP can end in a point, whose
//    cutoff later cuts may use);
//  - the global dual bound rises to the phase's value, and the root LP keeps
//    its rows and its objective;
//  - a round of the root cut loop takes the cuts from the pool: the LP's
//    objective rises and its rows are pool cuts, entry by entry;
//  - an LP that holds cuts: the phase does not run.  It separates on a copy
//    of the LP, and giving up the copy's rows returns their cuts to the pool;
//    a cut the root LP holds as well would age out of the pool, the next cut
//    would take its slot, and the LP's row would then stand for that cut.
#include <cmath>
#include <cstdio>
#include <functional>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/CutSeparation.h"
#include "beers/bnb/SeparationDiagnostics.h"
#include "beers/bnb/TreeWorker.h"
#include "beers/lp_data/Highs.h"

namespace {

using beers_test::check;

constexpr HighsInt kBinaries = 6;
constexpr HighsInt kPairs = 2;
constexpr HighsInt kRows = 5;

// min c x - y + ...: binaries x, pairs y_j >= 0 complementary to l_j >= 0;
// knapsack rows over x and y with fractional right-hand sides, and one row
// over the l_j alone, as the follower's stationarity rows are.
HighsLp model(unsigned seed) {
  std::mt19937 gen(seed);
  std::uniform_int_distribution<int> coef(2, 13);
  HighsLp lp;
  lp.num_col_ = kBinaries + 2 * kPairs;
  lp.num_row_ = kRows + 1;
  std::vector<std::vector<double>> a(lp.num_row_,
                                     std::vector<double>(lp.num_col_, 0.0));
  for (HighsInt i = 0; i < kRows; ++i) {
    double sum = 0.0;
    for (HighsInt j = 0; j < kBinaries; ++j) sum += a[i][j] = coef(gen);
    for (HighsInt j = 0; j < kPairs; ++j) a[i][kBinaries + j] = 1.0;
    lp.row_lower_.push_back(-kHighsInf);
    lp.row_upper_.push_back(std::floor(0.5 * sum) + 0.5);
  }
  for (HighsInt j = 0; j < kPairs; ++j) a[kRows][kBinaries + kPairs + j] = 1.0;
  lp.row_lower_.push_back(0.5);
  lp.row_upper_.push_back(kHighsInf);
  for (HighsInt j = 0; j < lp.num_col_; ++j) {
    const bool binary = j < kBinaries;
    const bool primal = j < kBinaries + kPairs;
    lp.col_cost_.push_back(binary ? -double(coef(gen)) : primal ? -0.7 : 0.0);
    lp.col_lower_.push_back(0.0);
    lp.col_upper_.push_back(binary ? 1.0 : 3.0);
    lp.integrality_.push_back(binary ? HighsVarType::kInteger
                                     : HighsVarType::kContinuous);
  }
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_.assign(1, 0);
  for (HighsInt j = 0; j < lp.num_col_; ++j) {
    for (HighsInt i = 0; i < lp.num_row_; ++i)
      if (a[i][j] != 0.0) {
        lp.a_matrix_.index_.push_back(i);
        lp.a_matrix_.value_.push_back(a[i][j]);
      }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  lp.setMatrixDimensions();
  for (HighsInt j = 0; j < kPairs; ++j)
    lp.bilevel_.pairs.emplace_back(kBinaries + j, kBinaries + kPairs + j);
  return lp;
}

// The largest value of the cut's left-hand side over the points of `lp` with
// an objective of at most `cutoff`.
double largestActivity(const HighsLp& lp, double cutoff, HighsInt len,
                       const HighsInt* inds, const double* vals) {
  double largest = -kHighsInf;
  std::vector<HighsInt> all(lp.num_col_);
  std::iota(all.begin(), all.end(), 0);
  for (int x = 0; x < (1 << kBinaries); ++x)
    for (int side = 0; side < (1 << kPairs); ++side) {
      HighsLp fixed = lp;
      fixed.bilevel_.clear();
      fixed.integrality_.clear();
      fixed.sense_ = ObjSense::kMaximize;
      fixed.col_cost_.assign(lp.num_col_, 0.0);
      for (HighsInt k = 0; k < len; ++k) fixed.col_cost_[inds[k]] = vals[k];
      for (HighsInt j = 0; j < kBinaries; ++j)
        fixed.col_lower_[j] = fixed.col_upper_[j] = (x >> j) & 1;
      for (HighsInt j = 0; j < kPairs; ++j)
        fixed.col_upper_[kBinaries + (((side >> j) & 1) ? kPairs : 0) + j] = 0;
      Highs h;
      h.setOptionValue("output_flag", false);
      h.setOptionValue("threads", 1);
      h.passModel(fixed);
      if (cutoff < kHighsInf) h.addRow(-kHighsInf, cutoff, lp.num_col_,
                                       all.data(), lp.col_cost_.data());
      h.run();
      if (h.getModelStatus() == HighsModelStatus::kOptimal)
        largest = std::max(largest, h.getInfo().objective_function_value);
    }
  return largest;
}

// Every cut row of the LP is the pool cut it stands for, entry by entry.
bool rowsArePoolCuts(const LpRelaxation& relaxation) {
  HighsLp lp;
  relaxation.exportLp(lp);
  lp.a_matrix_.ensureRowwise();
  for (HighsInt i = relaxation.getNumModelRows(); i < lp.num_row_; ++i) {
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    relaxation.getRow(i, len, inds, vals);
    std::vector<double> dense(lp.num_col_, 0.0);
    for (HighsInt k = 0; k < len; ++k) dense[inds[k]] += vals[k];
    for (HighsInt k = lp.a_matrix_.start_[i]; k < lp.a_matrix_.start_[i + 1];
         ++k)
      dense[lp.a_matrix_.index_[k]] -= lp.a_matrix_.value_[k];
    for (double d : dense)
      if (std::fabs(d) > 1e-9) return false;
  }
  return true;
}

struct Counts {
  int lifted = 0;
  int cuts = 0;
  int held = 0;
};

// Sets up the root LP of model(seed) and hands it to `test`.
void atRoot(HighsProfiling& profiling, unsigned seed,
            const std::function<void(const HighsLp&, BranchAndBoundData&,
                                     TreeWorker&)>& test) {
  const HighsLp lp = model(seed);
  BeersOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  HighsCallback callback(nullptr);
  const HighsSolution start;
  BranchAndBound solver(callback, options, lp, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  // No start solution and no solution file (BranchAndBound::run sets both).
  solver.improving_solution_file_ = nullptr;
  solver.solution_objective_ = kHighsInf;
  solver.runMipPresolve(-1);
  BranchAndBoundData& data = *solver.mipdata_;
  check(solver.numCol() == lp.num_col_ && solver.numRow() == lp.num_row_,
        "the model reaches the root as it is");
  // What run() and the root evaluation set up for the separators.
  data.counters_.separation_diagnostics.reset(
      new beers::bnb::SeparationDiagnostics());
  solver.separation_diagnostics_ = data.counters_.separation_diagnostics.get();
  data.root_eval_active_ = true;
  data.getLp().setProfiling(&profiling);
  data.runSetup();
  data.getLp().loadModel();
  data.getLp().resolveLp();
  data.workers.emplace_back(solver, &data.getLp(), &data.getDomain(),
                            &data.getCutPool(), &data.getConflictPool(),
                            &data.getPseudoCost());
  test(lp, data, data.workers[0]);
}

void testSeed(HighsProfiling& profiling, unsigned seed, Counts& counts) {
  const std::string name = "seed " + std::to_string(seed) + ": ";
  atRoot(profiling, seed, [&](const HighsLp& lp, BranchAndBoundData& data,
                              TreeWorker& worker) {
    const double start = data.getLp().getObjective();
    check(!data.rootIntegerCutPhase(worker), name + "the root stays open");
    check(data.getLp().numRows() == lp.num_row_ &&
              data.getLp().getObjective() == start,
          name + "the phase leaves the root LP as it is");
    const double reached = data.lower_bound;
    if (!(reached > start + 1e-6)) return;
    ++counts.lifted;
    HighsCutPool& pool = data.getCutPool();
    for (HighsInt cut = 0; cut < pool.getMatrix().getNumRows(); ++cut) {
      if (pool.getRhs()[cut] == kHighsInf) continue;
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      pool.getCut(cut, len, inds, vals);
      ++counts.cuts;
      check(largestActivity(lp, data.upper_limit, len, inds, vals) <=
                pool.getRhs()[cut] + 1e-5,
            name + "cut " + std::to_string(cut) + " holds");
    }

    CutSeparation separation(worker);
    separation.setLpRelaxation(&data.getLp());
    LpRelaxation::Status status = data.evaluateRootLp(worker);
    if (status == LpRelaxation::Status::kInfeasible) return;
    separation.separationRound(data.getDomain(), status);
    check(data.getLp().numRows() > lp.num_row_ &&
              data.getLp().getObjective() > start,
          name + "the cut loop takes cuts from the pool");
    check(rowsArePoolCuts(data.getLp()), name + "the LP rows are pool cuts");

    const HighsInt rows = data.getLp().numRows();
    data.rootIntegerCutPhase(worker);
    ++counts.held;
    // Ages out every cut that no LP holds.
    for (int i = 0; i < 200; ++i) data.getCutPool().performAging();
    check(data.getLp().numRows() == rows && rowsArePoolCuts(data.getLp()),
          name + "a root LP with cuts keeps them");
  });
}

}  // namespace

int main() {
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  if (owner.initializeMultiThreading() != HighsStatus::kOk) return 1;
  HighsProfiling profiling;
  owner.initializeSingleThreadedProfiling(&profiling);
  Counts counts;
  for (unsigned seed = 0; seed < 8; ++seed) testSeed(profiling, seed, counts);
  std::printf("%d models with a lift, %d cuts checked, %d roots with cuts\n",
              counts.lifted, counts.cuts, counts.held);
  check(counts.lifted >= 4 && counts.cuts >= 100 && counts.held >= 4,
        "enough models exercise the phase");
  return beers_test::failures ? 1 : 0;
}
