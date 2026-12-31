// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The stock heuristics on a pair model with integer columns
// (bilevel_relaxation_heuristics) through the public Highs API.  A point of
// theirs that violates a pair reaches the heuristic hook at
// kRelaxationPoint and never becomes an incumbent: the hook here offers it
// back as it is, which the acceptance refuses, and the solve ends at the
// optimum by enumeration.  With the option off the call point is not used.
#define CATCH_CONFIG_MAIN
#include <cmath>
#include <random>
#include <vector>

#include "ComplTestModels.hpp"
#include "beers/bnb/MipHeuristicHook.h"
#include "beers/lp_data/Highs.h"
#include "catch.hpp"

using namespace compl_test_models;

namespace {

constexpr HighsInt kPairs = 4;
constexpr HighsInt kBinaries = 4;

// buildModel(kPairs), whose cheapest points violate every pair, with
// binaries z_i of positive cost and rows x_i <= z_i + 0.25: the part of the
// model the rows connect to the binaries holds every pair's primal side.
ComplModel mixedModel() {
  ComplModel m = buildModel(kPairs);
  HighsLp& lp = m.lp;
  const HighsInt base = lp.num_col_;
  lp.integrality_.assign(base, HighsVarType::kContinuous);
  std::vector<double> dense(lp.num_row_ * base, 0.0);
  std::vector<std::vector<std::pair<HighsInt, double>>> cols(base + kBinaries);
  for (HighsInt j = 0; j < base; ++j)
    for (HighsInt k = lp.a_matrix_.start_[j]; k < lp.a_matrix_.start_[j + 1];
         ++k)
      cols[j].push_back({lp.a_matrix_.index_[k], lp.a_matrix_.value_[k]});
  for (HighsInt i = 0; i < kBinaries; ++i) {
    const HighsInt row = lp.num_row_ + i;
    cols[i].push_back({row, 1.0});
    cols[base + i].push_back({row, -1.0});
    lp.row_lower_.push_back(-kHighsInf);
    lp.row_upper_.push_back(0.25);
    lp.col_cost_.push_back(0.4);
    lp.col_lower_.push_back(0.0);
    lp.col_upper_.push_back(1.0);
    lp.integrality_.push_back(HighsVarType::kInteger);
  }
  lp.num_row_ += kBinaries;
  lp.num_col_ += kBinaries;
  lp.a_matrix_.start_.assign(1, 0);
  lp.a_matrix_.index_.clear();
  lp.a_matrix_.value_.clear();
  for (const auto& col : cols) {
    for (const auto& e : col) {
      lp.a_matrix_.index_.push_back(e.first);
      lp.a_matrix_.value_.push_back(e.second);
    }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  return m;
}

double optimum(const ComplModel& m) {
  double best = kHighsInf;
  const HighsInt base = m.lp.num_col_ - kBinaries;
  for (int z = 0; z < (1 << kBinaries); ++z) {
    ComplModel fixed = m;
    for (HighsInt i = 0; i < kBinaries; ++i)
      fixed.lp.col_lower_[base + i] = fixed.lp.col_upper_[base + i] =
          (z >> i) & 1;
    best = std::min(best, enumerateOptimum(fixed));
  }
  return best;
}

// The largest violation of a column pair (first at its lower bound 0, or at
// its upper bound 2 for the pairs of buildModel at the upper side).
double pairViolation(const ComplModel& m, const std::vector<double>& x) {
  double worst = 0.0;
  for (const PairSpec& p : m.pairs) {
    const double s =
        p.at_upper ? m.lp.col_upper_[p.s] - x[p.s] : x[p.s] - m.lp.col_lower_[p.s];
    worst = std::max(worst, std::min(s, x[p.lam]));
  }
  return worst;
}

class OfferBack : public MipHeuristicHook {
 public:
  explicit OfferBack(const ComplModel& m) : m_(m) {}
  bool completionAvailable() const override { return true; }
  int points = 0;
  int violating = 0;
  int accepted = 0;
  double worst_integrality = 0.0;
  void runHeuristics(MipHeuristicCallPoint call_point,
                     const HighsCallbackOutput& out,
                     HighsCallbackInput& in) override {
    if (call_point != MipHeuristicCallPoint::kRelaxationPoint) return;
    ++points;
    const std::vector<double>& x = out.mip_solution;
    REQUIRE((HighsInt)x.size() == m_.lp.num_col_);
    for (HighsInt i = m_.lp.num_col_ - kBinaries; i < m_.lp.num_col_; ++i)
      worst_integrality =
          std::max(worst_integrality, std::fabs(x[i] - std::round(x[i])));
    if (pairViolation(m_, x) <= 1e-6) return;
    ++violating;
    accepted += in.trySolution((HighsInt)x.size(), x.data());
  }

 private:
  const ComplModel& m_;
};

}  // namespace

TEST_CASE("relaxation-point-is-no-incumbent", "[relaxation_points]") {
  const ComplModel m = mixedModel();
  const double best = optimum(m);
  // the enumeration ran on a scheduler of all threads
  Highs::resetGlobalScheduler(true);
  int violating = 0;
  for (const bool on : {true, false})
    for (HighsInt seed = 0; seed < 20; ++seed) {
      Highs h;
      h.setOptionValue("output_flag", false);
      h.setOptionValue("threads", 1);
      h.setOptionValue("mip_rel_gap", 0.0);
      REQUIRE(h.setOptionValue("random_seed", seed) == HighsStatus::kOk);
      REQUIRE(h.setOptionValue("bilevel_relaxation_heuristics", on) ==
              HighsStatus::kOk);
      REQUIRE(h.passModel(m.lp) == HighsStatus::kOk);
      for (const PairSpec& p : m.pairs)
        REQUIRE(h.addComplementarityPair(p.s, p.lam, p.at_upper) ==
                HighsStatus::kOk);
      for (const RowPairSpec& rp : m.row_pairs)
        REQUIRE(h.addComplementarityRowPair(rp.row, rp.lam, 1) ==
                HighsStatus::kOk);
      OfferBack hook(m);
      h.setMipHeuristicHook(&hook);
      REQUIRE(h.run() == HighsStatus::kOk);
      REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
      REQUIRE(std::fabs(h.getInfo().objective_function_value - best) <= 1e-5);
      REQUIRE(hook.accepted == 0);
      REQUIRE(hook.worst_integrality <= 1e-6);
      if (on)
        violating += hook.violating;
      else
        REQUIRE(hook.points == 0);
      h.setMipHeuristicHook(nullptr);
    }
  // The case is not vacuous: the heuristics do hand over violating points.
  REQUIRE(violating > 0);
}
