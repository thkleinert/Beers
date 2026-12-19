/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/PairModelView.h
 * @brief What the lambda clean-up (LambdaCleanup.h) and the lambda probe
 * (LambdaProbe.h) read of the MIP solver: the presolved model, its pair
 * valuation over the row-wise matrix, the feasibility tolerance, the
 * presolve row scales, and the solver's options, timer and profiling.
 *
 * A view: every member points to data owned elsewhere.  In a solve,
 * HighsMipSolverData::pairModelView fills it from the solver; a test fills
 * it directly.  Valid while that data is not rebuilt.
 */
#ifndef BEERS_MIP_PAIR_MODEL_VIEW_H_
#define BEERS_MIP_PAIR_MODEL_VIEW_H_

#include <vector>

#include "beers/bnb/PairValuation.h"
#include "beers/lp_data/HighsLp.h"
#include "util/HighsInt.h"

class HighsOptions;
class HighsTimer;
struct HighsProfiling;
namespace presolve {
class HighsPostsolveStack;
}

namespace beers {
namespace mip {

struct PairModelView {
  // The model the pairs and the row-wise matrix belong to (the presolved
  // model in a solve): pair lists, costs, column and row bounds,
  // integrality.
  const HighsLp* model;
  PairValuation pairs;
  // HighsMipSolverData::feastol.
  double feastol;
  // The cumulative presolve scaling of each original row
  // (HighsMipSolverData::orig_row_scale_; empty until a row is scaled) and
  // the postsolve stack that maps presolved rows to original rows.  `postsolve`
  // is read only when `orig_row_scale` is not empty.
  const std::vector<double>* orig_row_scale;
  const presolve::HighsPostsolveStack* postsolve;
  const HighsOptions* options;
  const HighsTimer* timer;
  HighsProfiling* profiling;

  // |scale| of presolved row `row` (1 when unscaled or not an original row).
  double presolvedRowScale(HighsInt row) const;
  // The column's type in `model` (continuous when the model has no
  // integrality).
  HighsVarType variableType(HighsInt col) const {
    if (model->integrality_.empty()) return HighsVarType::kContinuous;
    return model->integrality_[col];
  }
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_PAIR_MODEL_VIEW_H_
