#include <algorithm>

#include "Beers.h"
#include "TestUtil.hpp"
#include "mip/BeersMipSolver.h"
#include "mip/BeersMipSolverData.h"

namespace {

void checkRestarts(BeersProfiling& profiling, bool appendInitially,
                   BeersInt cutAtRestart) {
  using beers_test::check;

  // The original row x + y >= 2 implies the SD row 2x + y >= 2 and
  // the lower-only cut x + 2y >= 2. Keep presolve reductions off so
  // the test isolates restart bookkeeping and cut-pool reinsertion.
  BeersLp original;
  original.num_col_ = 2;
  original.num_row_ = 1;
  original.col_cost_ = {1, 1};
  original.col_lower_ = {0, 0};
  original.col_upper_ = {10, 10};
  original.row_lower_ = {2};
  original.row_upper_ = {kBeersInf};
  original.integrality_ = {BeersVarType::kInteger, BeersVarType::kInteger};
  original.a_matrix_.start_ = {0, 1, 2};
  original.a_matrix_.index_ = {0, 0};
  original.a_matrix_.value_ = {1, 1};
  original.setMatrixDimensions();
  auto& sd = original.bilevel_.sd_template;
  sd.aggregate_root = true;
  sd.base_index = {0, 1};
  sd.base_value = {2, 1};
  sd.base_const = -2;

  BeersOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  options.bilevel_sd_root_block = appendInitially;
  BeersCallback callback(nullptr);
  const BeersSolution start;
  BeersMipSolver solver(callback, options, original, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  BeersMipSolverData& data = *solver.mipdata_;
  data.getLp().setProfiling(&profiling);
  check(data.sd_root_agg_rows_done == appendInitially &&
            solver.numRow() == (appendInitially ? 2 : 1),
        "initial SD delivery follows the option");
  options.bilevel_sd_root_block = true;

  for (BeersInt restart = 1; restart <= 2; ++restart) {
    // Keep a starting basis from before the restart, including the case
    // where the SD row is first appended after this basis was captured.
    data.firstrootbasis.col_status.assign(2, BeersBasisStatus::kLower);
    data.firstrootbasis.row_status.assign(solver.numRow(),
                                          BeersBasisStatus::kBasic);
    data.firstrootbasis.valid = true;
    data.getLp().loadModel();
    const bool addCut = restart == cutAtRestart;
    if (addCut) {
      // Simulate a rolled-in lower-only LP row. Cut-pool storage has to
      // normalize it to -x - 2y <= -2.
      BeersCutSet cuts;
      cuts.cutindices = {0};
      cuts.cutpools = {0};
      cuts.lower_ = {2};
      cuts.upper_ = {kBeersInf};
      cuts.ARstart_ = {0, 2};
      cuts.ARindex_ = {0, 1};
      cuts.ARvalue_ = {1, 2};
      data.getLp().addCuts(cuts);
    }
    data.performRestart();

    check(data.numRestarts == restart &&
              solver.modelstatus_ == BeersModelStatus::kNotset,
          "restart completed");
    check(data.sd_root_agg_rows_done && solver.numRow() == 2 &&
              solver.rowLower(1) == 2 &&
              solver.rowUpper(1) == kBeersInf,
          "the lower-only SD row remains a model row");
    check(data.firstrootbasis.row_status.size() == 2 &&
              data.firstrootbasis.row_status[1] == BeersBasisStatus::kBasic,
          "the restarted basis includes the SD row");
    check(data.postSolveStack.getNumRowIndex() == 2 &&
              data.postSolveStack.getOrigNumRow() == 2 &&
              data.postSolveStack.getOrigRowIndex(1) == 1,
          "the postsolve row map retains the SD row's index");

    const BeersCutPool& pool = data.getCutPool();
    check(pool.getNumCuts() == (addCut ? 1 : 0),
          "the pool contains only temporary rows present at restart");
    if (addCut) {
      const auto& rhs = pool.getRhs();
      const auto normalized = std::find(rhs.begin(), rhs.end(), -2);
      check(normalized != rhs.end(), "the pool has the cut's finite side");
      if (normalized == rhs.end()) continue;
      BeersInt length;
      const BeersInt* indices;
      const double* values;
      pool.getCut(normalized - rhs.begin(), length, indices, values);
      check(length == 2 && indices[0] == 0 && values[0] == -1 &&
                indices[1] == 1 && values[1] == -2,
            "lower-only temporary row is stored with the finite side negated");
    }
  }
}

void checkPairBound(BeersProfiling& profiling) {
  using beers_test::check;

  // Both columns participate in x*y = 0. With y <= 6 and x - y <= 6,
  // the appended row x + y <= 6 is valid on either complementarity side.
  // It tightens x's upper bound from 10 in the LP relaxation.
  BeersLp original;
  original.num_col_ = 2;
  original.num_row_ = 1;
  original.col_cost_ = {-1, 1};
  original.col_lower_ = {0, 0};
  original.col_upper_ = {10, 6};
  original.row_lower_ = {-kBeersInf};
  original.row_upper_ = {6};
  original.integrality_.assign(2, BeersVarType::kContinuous);
  original.a_matrix_.start_ = {0, 1, 2};
  original.a_matrix_.index_ = {0, 0};
  original.a_matrix_.value_ = {1, -1};
  original.setMatrixDimensions();
  original.bilevel_.pairs.emplace_back(0, 1);
  auto& sd = original.bilevel_.sd_template;
  sd.aggregate_root = true;
  sd.base_index = {0, 1};
  sd.base_value = {-1, -1};
  sd.base_const = 6;

  BeersOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  // Isolate the row-derived bound from probing the complementarity sides.
  options.bilevel_presolve_compl_probing = false;
  options.presolve_rule_off = BeersInt{1} << kPresolveRuleProbing;
  BeersCallback callback(nullptr);
  const BeersSolution start;
  BeersMipSolver solver(callback, options, original, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  BeersMipSolverData& data = *solver.mipdata_;
  data.getLp().setProfiling(&profiling);
  check(solver.numRow() == 2 && solver.model_->col_upper_[0] == 10,
        "the SD row is present before the pair-member bound is tightened");

  options.presolve = "on";
  data.getLp().loadModel();
  data.performRestart();
  check(solver.modelstatus_ == BeersModelStatus::kNotset &&
            solver.numCol() == 2 && solver.model_->bilevel_.pairs.size() == 1,
        "the pair remains active after restart presolve");
  check(solver.numCol() == 2 && beers_test::near(solver.model_->col_upper_[0], 6),
        "restart presolve writes the SD-derived upper bound to the pair member");
}

}  // namespace

int main() {
  Beers owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  if (owner.initializeMultiThreading() != BeersStatus::kOk) return 1;
  BeersProfiling profiling;
  owner.initializeSingleThreadedProfiling(&profiling);
  checkRestarts(profiling, true, 1);
  checkRestarts(profiling, false, 2);
  checkRestarts(profiling, false, 1);
  checkPairBound(profiling);

  return beers_test::failures ? 1 : 0;
}
