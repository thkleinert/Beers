// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The dual of a row pair counts as zero when |value| * dual_weight is within
// the feasibility tolerance (HighsLp::ComplementarityRowPair).  Checked here:
// the weights the KKT model registers, the scale presolve needs to weigh a
// presolved column (PostsolveStack::columnScale), and the verdict in the
// original space.  The instances synth_row_dual_* cover the rules of presolve.
//
// usage: TestRowPairDualWeight <synth_row_dual_tiny>

#include <cmath>
#include <string>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/ComplementarityPairCheck.h"
#include "beers/core/kkt_model.h"
#include "beers/core/kkt_reformulation.h"
#include "beers/lp_data/BeersOptions.h"
#include "beers/lp_data/Highs.h"
#include "beers/lp_data/HighsLp.h"
#include "beers/presolve/PostsolveStack.h"
#include "beers/presolve/Presolver.h"

namespace {

using beers_test::check;

// min 0, two equations in x0 .. x2 in [0, 8] with entries from 1 to 4e9.
HighsLp scaledModel() {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_.assign(3, 0);
  lp.col_lower_.assign(3, 0);
  lp.col_upper_.assign(3, 8);
  lp.row_lower_.assign(2, 1);
  lp.row_upper_.assign(2, 1);
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 2, 3, 5};
  lp.a_matrix_.index_ = {0, 1, 1, 0, 1};
  lp.a_matrix_.value_ = {1e6, 3, 1000, 4e9, 1};
  return lp;
}

// columnScale is the factor of the presolved column in the postsolve map.
void checkAgainstMap(presolve::PostsolveStack& stack,
                     const std::string& what) {
  const std::vector<HighsInt> cols = {0, 1, 2};
  presolve::PostsolveStack::AffinePrimalMap map;
  if (!stack.buildAffinePrimalMap(cols, map)) {
    check(false, what + ": postsolve map");
    return;
  }
  for (HighsInt col : cols) {
    const auto& terms = map.expr[col].lin;
    check(terms.size() == 1 && terms[0].first == col &&
              std::fabs(double(terms[0].second)) == stack.columnScale(col),
          what + ": scale of x" + std::to_string(col));
  }
}

void checkColumnScale() {
  presolve::PostsolveStack stack;
  stack.initializeIndexMaps(2, 3);
  checkAgainstMap(stack, "no transform");
  stack.linearTransform(1, -8.0, 3.0);
  stack.linearTransform(1, 0.5, 0.0);
  checkAgainstMap(stack, "two transforms");
  check(stack.columnScale(1) == 4, "two transforms: 8 * 0.5");

  // The final scaling of two presolve rounds on one stack, as at a restart.
  HighsLp lp = scaledModel();
  BeersOptions options;
  options.output_flag = false;
  presolve::PostsolveStack rounds;
  rounds.initializeIndexMaps(lp.num_row_, lp.num_col_);
  for (int round = 1; round <= 2; ++round) {
    presolve::Presolver presolve;
    if (!presolve.okSetInput(lp, options, -1)) {
      check(false, "scaling rounds: okSetInput");
      return;
    }
    presolve.scaleMIP(rounds);
    checkAgainstMap(rounds, "scaling round " + std::to_string(round));
    for (HighsInt col = 0; col < 3; ++col)
      check(lp.col_upper_[col] * rounds.columnScale(col) == 8,
            "scaling round " + std::to_string(round) + ": bound of x" +
                std::to_string(col));
    // the next round finds a model that needs another scaling
    for (HighsInt k = 0; k < lp.a_matrix_.start_[1]; ++k)
      lp.a_matrix_.value_[k] *= 4096;
  }
  check(rounds.columnScale(0) != 1, "scaling rounds: x0 is scaled");
}

// Deleting a row through the API keeps the weights of the other pairs.
void checkDeletedRow() {
  Highs h;
  h.setOptionValue("output_flag", false);
  HighsLp lp = scaledModel();
  lp.row_lower_.assign(2, -kHighsInf);
  h.passModel(lp);
  h.addComplementarityRowPair(0, 0, 1, 1e6);
  h.addComplementarityRowPair(1, 1, 1, 1000);
  h.deleteRows(0, 0);
  const auto& pairs = h.getLp().bilevel_.row_pairs;
  check(pairs.size() == 1 && pairs[0].first == 0 && pairs[0].second == 1 &&
            pairs[0].dual_weight == 1000,
        "deleted row: the other pair keeps its weight");
}

// synth_row_dual_tiny: 1e10 x + 3e10 y0 <= 7e10, 4e10 y1 + 3e10 y2 <= 9e10.
// Duality fixing settles y0 and its row; the pair of the other row is left.
void checkRegistration(const std::string& stem) {
  beers::core::KktReformulation problem(stem + ".mps", stem + ".aux",
                                        beers::core::RelaxationMode::LP_LP);
  problem.model().build_model();
  const auto& pairs = problem.model().kkt_model().getLp().bilevel_.row_pairs;
  check(pairs.size() == 1 && pairs[0].dual_weight == 4e10,
        "registration: the largest follower coefficient of the row");
}

// A pair of a row with the bound 0, judged at a tolerance of 1e-6.
void checkVerdict() {
  using beers::bnb::complPairViolated;
  auto violated = [](double slack, double dual, double weight) {
    return complPairViolated(-slack, 0, true, dual, 1e-6, weight);
  };
  check(!violated(1e6, 1e-6, 1), "verdict: dual 1e-6, weight 1");
  check(violated(1e6, 1e-6, 1e6), "verdict: dual 1e-6, weight 1e6");
  check(!violated(1e6, 9e-13, 1e6), "verdict: dual 9e-13, weight 1e6");
  check(!violated(5e-7, 3, 1e6), "verdict: slack zero");
  check(!violated(8e-6, 5e-11, 1e6), "verdict: slack from rounding");
  check(violated(8e-6, 3, 1e6), "verdict: slack above the tolerance");
  check(!violated(1e6, -9e-7, 1e6), "verdict: negative within the tolerance");
  check(beers::bnb::complPairBranchable(-1e6, 0, true, 1e-6, 1e-6, 1e6),
        "verdict: a violated pair can be branched on");
}

// The walk over the pairs of the original model, which the final check and
// the search for violated pairs use, hands out each row pair's weight.
void checkOriginalWalk() {
  using RowPair = HighsLp::ComplementarityRowPair;
  using ColPair = HighsLp::ComplementarityPair;
  RowPair pair(0, 1, true, 0.0);
  pair.dual_weight = 1e6;
  const ColPair col_pair(0, 1);
  const double x[] = {0, 1e-6}, ax[] = {-1e6};
  double row_weight = 0, col_weight = 0;
  beers::bnb::forEachOriginalSpacePair(
      1, 1, x, ax,
      [&](size_t) {
        beers::bnb::OriginalPairSite<ColPair> site;
        site.pair = &col_pair;
        site.value = 0;
        site.dual = 1;
        return site;
      },
      [&](size_t) {
        beers::bnb::OriginalPairSite<RowPair> site;
        site.pair = &pair;
        site.value = 0;
        site.dual = 1;
        return site;
      },
      [&](bool is_row, size_t, double, double, bool, double, double weight) {
        (is_row ? row_weight : col_weight) = weight;
      });
  check(row_weight == 1e6, "original walk: row pair");
  check(col_weight == 1, "original walk: column pair");
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) return 2;
  checkColumnScale();
  checkDeletedRow();
  checkRegistration(argv[1]);
  checkVerdict();
  checkOriginalWalk();
  return beers_test::failures ? 1 : 0;
}
