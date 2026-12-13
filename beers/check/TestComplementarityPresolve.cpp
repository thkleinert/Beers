// Presolve with complementarity pairs: the scratch bound tightening of the
// pair certificates on a KKT model, the registration of row pairs, the
// remap of the pairs when columns and rows are deleted, and a
// complementarity doubleton that must keep the integrality of its leader
// column.
// Available under the MIT License; see LICENSE.
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include "Beers.h"
#include "catch.hpp"

const bool dev_run = false;

TEST_CASE("compl-scratch-fbbt", "[beers_test_presolve]") {
  // Component C2 of the lower-level presolve spec: the certificates of
  // complementarityBoundTighten are strengthened from one-level residuals
  // over committed hard bounds to a bounded scratch fixpoint FBBT
  // (BEERS_COMPL_FBBT_ROUNDS, default 2).  The instance is the KKT
  // reformulation of BOBILib general20-20-20-20-20-2, the motivating class:
  // cols 0-39 are the leader x, 40-79 the follower y, 80-119 the follower
  // row duals lambda_20..59, 120-159 the y lower-bound duals; rows 20-59
  // are the follower rows (paired with their duals), 60-99 stationarity.
  // The 20 'inter' follower rows imply finite y upper bounds, but the y
  // columns are pair members, so those facts are never recorded as implied
  // bounds and one-level certificates (the K=0 behaviour) see none of them:
  // no pair resolves in presolve.  The scratch pass propagates through the
  // members, and (BEERS_COMPL_FBBT_LOG=1 shows the firings with original
  // indices):
  //   - y22 >= 84 > 0        -> lambda_lb_y22 (col 142) := 0  (col rule)
  //   - max act(lower_20) 96 < rhs 148 -> lambda_20 (col 80) := 0
  //                                                      (non-binding rule)
  //   - the stationarity doubleton then pins lambda_22 = 1e5 > 0 -> row
  //     lower_22 (row 22) is pinned active            (pin-row-active rule)
  // plus one further cascade fixing (y20), resolving 2 column pairs and 2
  // row pairs.
  std::string model_file = std::string(BEERS_INSTANCE_ROOT) +
                           "/general20-20-20-20-20-2.kkt.mps";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  // Register the complementarity pairs of the KKT reformulation: column
  // pairs (y_j, lambda_lb_y_j) and row pairs (follower row i, lambda_i).
  for (BeersInt i = 0; i < 40; i++) {
    REQUIRE(beers.addComplementarityPair(40 + i, 120 + i) == BeersStatus::kOk);
    REQUIRE(beers.addComplementarityRowPair(20 + i, 80 + i) ==
            BeersStatus::kOk);
  }

  REQUIRE(beers.presolve() == BeersStatus::kOk);
  const BeersLp& presolved = beers.getPresolvedLp();
  // The env knob is read once per process; only assert the strengthened
  // outcome when the default (or an explicit positive round count) applies.
  const char* rounds_env = std::getenv("BEERS_COMPL_FBBT_ROUNDS");
  const bool scratch_on = rounds_env == nullptr || std::atoi(rounds_env) > 0;
  if (scratch_on) {
    REQUIRE(presolved.bilevel_.pairs.size() <= 38);
    REQUIRE(presolved.bilevel_.row_pairs.size() <= 38);
  } else {
    // K=0 gives the one-level certificates exactly: nothing resolves.
    REQUIRE(presolved.bilevel_.pairs.size() == 40);
    REQUIRE(presolved.bilevel_.row_pairs.size() == 40);
  }
  beers.resetGlobalScheduler(true);
}

TEST_CASE("compl-row-pair-registration", "[beers_test_presolve]") {
  // Row pairs carry explicit {at_upper, bound_val} metadata, mirroring the
  // column pairs: the residual side is stated once at registration instead
  // of being re-derived from the row's bound structure by every consumer.
  // This pins the registration contract -- including the ranged-row case,
  // which the metadata makes representable (one pair per side).
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  // Four rows over two columns: <= 5, >= 1, ranged [1, 5], and == 3.
  REQUIRE(beers.addCol(0.0, 0.0, 10.0, 0, nullptr, nullptr) ==
          BeersStatus::kOk);
  REQUIRE(beers.addCol(0.0, 0.0, 10.0, 0, nullptr, nullptr) ==
          BeersStatus::kOk);
  const BeersInt index[2] = {0, 1};
  const double value[2] = {1.0, 1.0};
  REQUIRE(beers.addRow(-kBeersInf, 5.0, 2, index, value) == BeersStatus::kOk);
  REQUIRE(beers.addRow(1.0, kBeersInf, 2, index, value) == BeersStatus::kOk);
  REQUIRE(beers.addRow(1.0, 5.0, 2, index, value) == BeersStatus::kOk);
  REQUIRE(beers.addRow(3.0, 3.0, 2, index, value) == BeersStatus::kOk);

  // One-sided rows infer their side: <= -> upper bound, >= -> lower bound.
  REQUIRE(beers.addComplementarityRowPair(0, 0) == BeersStatus::kOk);
  REQUIRE(beers.addComplementarityRowPair(1, 1) == BeersStatus::kOk);
  // A ranged row must name its side; inference is an error.
  REQUIRE(beers.addComplementarityRowPair(2, 0) == BeersStatus::kError);
  // ... and then carries one pair per side, like a bounded column's
  // lb-pair + ub-pair.
  REQUIRE(beers.addComplementarityRowPair(2, 0, 1) == BeersStatus::kOk);
  REQUIRE(beers.addComplementarityRowPair(2, 1, 0) == BeersStatus::kOk);
  // Equality rows are trivially resolved (residual identically zero) and
  // an explicit side on an infinite bound has an infinite residual.
  REQUIRE(beers.addComplementarityRowPair(3, 0) == BeersStatus::kError);
  REQUIRE(beers.addComplementarityRowPair(0, 0, 0) == BeersStatus::kError);
  REQUIRE(beers.addComplementarityRowPair(1, 1, 1) == BeersStatus::kError);

  const auto& rp = beers.getLp().bilevel_.row_pairs;
  REQUIRE(rp.size() == 4);
  REQUIRE(rp[0].first == 0);
  REQUIRE(rp[0].at_upper);
  REQUIRE(rp[0].bound_val == 5.0);
  REQUIRE(rp[1].first == 1);
  REQUIRE(!rp[1].at_upper);
  REQUIRE(rp[1].bound_val == 1.0);
  REQUIRE(rp[2].first == 2);
  REQUIRE(rp[2].at_upper);
  REQUIRE(rp[2].bound_val == 5.0);
  REQUIRE(rp[3].first == 2);
  REQUIRE(!rp[3].at_upper);
  REQUIRE(rp[3].bound_val == 1.0);
  beers.resetGlobalScheduler(true);
}

TEST_CASE("compl-pair-delete-remap", "[beers_test_presolve]") {
  // deleteCols/deleteRows compact the LP's index spaces, and every index in
  // bilevel_ addresses THAT space.  Without a remap the registered pairs
  // silently come to address unrelated columns/rows -- an in-range, plausible
  // index, so nothing crashes and the model quietly changes meaning.
  //
  // Read the assertions as an instrument: with the remap missing, every
  // `pairs[k].first/second` and `row_pairs[k].first` below keeps its
  // PRE-deletion value, so each shifted expectation fails.
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  for (BeersInt col = 0; col < 6; col++)
    REQUIRE(beers.addCol(0.0, 0.0, 10.0, 0, nullptr, nullptr) ==
            BeersStatus::kOk);
  const BeersInt index[2] = {0, 1};
  const double value[2] = {1.0, 1.0};
  for (BeersInt row = 0; row < 3; row++)
    REQUIRE(beers.addRow(-kBeersInf, 5.0, 2, index, value) == BeersStatus::kOk);

  REQUIRE(beers.addComplementarityPair(1, 4) == BeersStatus::kOk);
  REQUIRE(beers.addComplementarityPair(2, 5) == BeersStatus::kOk);
  REQUIRE(beers.addComplementarityRowPair(1, 4) == BeersStatus::kOk);

  // (a) interval deletion of a non-member column shifts every index above it
  REQUIRE(beers.deleteCols(0, 0) == BeersStatus::kOk);
  {
    const auto& p = beers.getLp().bilevel_.pairs;
    const auto& r = beers.getLp().bilevel_.row_pairs;
    REQUIRE(p.size() == 2);
    REQUIRE(p[0].first == 0);
    REQUIRE(p[0].second == 3);
    REQUIRE(p[1].first == 1);
    REQUIRE(p[1].second == 4);
    // The bound metadata must ride along with the index
    REQUIRE(!p[0].at_upper);
    REQUIRE(p[0].bound_val == 0.0);
    REQUIRE(r.size() == 1);
    REQUIRE(r[0].first == 1);   // row space untouched by a column deletion
    REQUIRE(r[0].second == 3);
    REQUIRE(r[0].at_upper);
    REQUIRE(r[0].bound_val == 5.0);
  }

  // (b) row deletion moves row_pairs only
  REQUIRE(beers.deleteRows(0, 0) == BeersStatus::kOk);
  {
    const auto& p = beers.getLp().bilevel_.pairs;
    const auto& r = beers.getLp().bilevel_.row_pairs;
    REQUIRE(p.size() == 2);
    REQUIRE(p[0].second == 3);
    REQUIRE(r.size() == 1);
    REQUIRE(r[0].first == 0);
    REQUIRE(r[0].second == 3);
  }

  // (c) set-form deletion of a column that IS a pair member: that pair can no
  // longer be expressed, so it is dropped (and reported); the other survives,
  // remapped.  Columns are now {0=s0, 1=s1, 2=?, 3=lam0, 4=lam1}; delete 3.
  const BeersInt del_set[1] = {3};
  REQUIRE(beers.deleteCols(1, del_set) == BeersStatus::kOk);
  {
    const auto& p = beers.getLp().bilevel_.pairs;
    const auto& r = beers.getLp().bilevel_.row_pairs;
    REQUIRE(p.size() == 1);
    REQUIRE(p[0].first == 1);
    REQUIRE(p[0].second == 3);
    REQUIRE(r.empty());  // its dual column was 3
  }

  // (d) mask-form deletion, on the surviving pair's primal side
  std::vector<BeersInt> mask(beers.getLp().num_col_, 0);
  mask[0] = 1;
  REQUIRE(beers.deleteCols(mask.data()) == BeersStatus::kOk);
  {
    const auto& p = beers.getLp().bilevel_.pairs;
    REQUIRE(p.size() == 1);
    REQUIRE(p[0].first == 0);
    REQUIRE(p[0].second == 2);
  }
  beers.resetGlobalScheduler(true);
}

TEST_CASE("complementarity-doubleton-retains-integer",
          "[beers_test_presolve_rules]") {
  // Three binary leader choices, with continuous complements y = 1 - x.
  // The best feasible choice is x = {1, 0, 1}: weight 6, objective 2.9.
  // Protecting y from substitution must not instead eliminate its integer x.
  // A presolve that loses the three integer restrictions solves the LP at
  // 2.625, repairs to 3.5 and declares that optimal.
  BeersLp lp;
  lp.num_col_ = 9;
  lp.num_row_ = 4;
  lp.col_cost_ = {0, 0, 0, 2, 2.9, 3.5, 0, 0, 0};
  lp.col_lower_.assign(9, 0);
  lp.col_upper_.assign(9, 1);
  lp.integrality_.assign(9, BeersVarType::kContinuous);
  for (BeersInt j = 0; j < 3; ++j) lp.integrality_[j] = BeersVarType::kInteger;
  lp.row_lower_ = {1, 1, 1, -kBeersInf};
  lp.row_upper_ = {1, 1, 1, 6};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4, 6, 9};
  lp.a_matrix_.index_ = {0, 3, 1, 4, 2, 5, 0, 1, 2};
  lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1, 2, 3, 4};

  {
    for (const std::string& presolve : {"off", "on"}) {
      INFO("presolve=" << presolve);
      Beers h;
      REQUIRE(h.setOptionValue("output_flag", false) == BeersStatus::kOk);
      REQUIRE(h.setOptionValue("presolve", presolve) == BeersStatus::kOk);
      REQUIRE(h.passModel(lp) == BeersStatus::kOk);
      for (BeersInt j = 0; j < 3; ++j)
        REQUIRE(h.addComplementarityPair(j + 3, j + 6) == BeersStatus::kOk);
      REQUIRE(h.run() == BeersStatus::kOk);
      REQUIRE(h.getModelStatus() == BeersModelStatus::kOptimal);
      REQUIRE(h.getObjectiveValue() == Approx(2.9));
      REQUIRE(h.getInfo().mip_dual_bound == Approx(2.9));
      const auto& value = h.getSolution().col_value;
      REQUIRE(2 * value[0] + 3 * value[1] + 4 * value[2] <= 6 + 1e-7);
      for (BeersInt j = 0; j < 3; ++j) {
        REQUIRE(std::abs(value[j] - std::round(value[j])) <= 1e-7);
        REQUIRE(value[j] + value[j + 3] == Approx(1));
        REQUIRE(std::abs(value[j + 3] * value[j + 6]) <= 1e-7);
        REQUIRE(h.getLp().integrality_[j] == BeersVarType::kInteger);
      }
      h.resetGlobalScheduler(true);
    }
  }
}
