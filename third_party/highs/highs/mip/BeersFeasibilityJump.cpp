/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/BeersMipSolverData.h"
#include "mip/feasibilityjump.hh"
#include "util/BeersSparseMatrix.h"

BeersModelStatus BeersMipSolverData::feasibilityJump() {
  // Feasibility jump is blind to complementarity pairs: any point it finds
  // is rejected by addIncumbent, so the run is pure wasted time. Skip it.
  if (!mipsolver.model_->bilevel_.pairs.empty() ||
      !mipsolver.model_->bilevel_.row_pairs.empty())
    return BeersModelStatus::kNotset;
  // This is the (presolved) model being solved
  const BeersLp* model = this->mipsolver.model_;
  const BeersLogOptions& log_options = mipsolver.options_mip_->log_options;
  double sense_multiplier = static_cast<double>(model->sense_);

#ifdef BEERSINT64
  // TODO(BenChampion,9999-12-31): make FJ work with 64-bit BeersInt
  beersLogUser(log_options, BeersLogType::kInfo,
               "Feasibility Jump code isn't currently compatible "
               "with a 64-bit HighsInt: skipping Feasibility Jump\n");
  return BeersModelStatus::kNotset;
#else

  bool found_integer_feasible_solution = false;
  std::vector<double> col_value(model->num_col_, 0.0);
  double objective_function_value;

  const bool use_incumbent = !incumbent.empty();

  // Configure Feasibility Jump and pass it the problem
  auto solver = external_feasibilityjump::FeasibilityJumpSolver(
      log_options,
      /* seed = */ mipsolver.options_mip_->random_seed,
      /* equalityTolerance = */ epsilon,
      /* violationTolerance = */ feastol);

  for (BeersInt col = 0; col < model->num_col_; ++col) {
    double lower = model->col_lower_[col];
    double upper = model->col_upper_[col];

    assert(model->integrality_[col] == BeersVarType::kContinuous ||
           model->integrality_[col] == BeersVarType::kInteger ||
           model->integrality_[col] == BeersVarType::kImplicitInteger);
    external_feasibilityjump::VarType fjVarType;
    if (model->integrality_[col] == BeersVarType::kContinuous) {
      fjVarType = external_feasibilityjump::VarType::Continuous;
    } else {
      fjVarType = external_feasibilityjump::VarType::Integer;
      lower = std::ceil(lower - feastol);
      upper = std::floor(upper + feastol);
    }

    const bool legal_bounds = lower <= upper && lower < kBeersInf &&
                              upper > -kBeersInf && !std::isnan(lower) &&
                              !std::isnan(upper);
    if (!legal_bounds) {
      beersLogUser(log_options, BeersLogType::kInfo,
                   "HighsMipSolverData::feasibilityJump() has detected "
                   "infeasible/illegal bounds [%g, %g] for "
                   "column %d: MIP is infeasible\n",
                   lower, upper, int(col));
      assert(legal_bounds);
      return BeersModelStatus::kInfeasible;
    }
    solver.addVar(fjVarType, lower, upper,
                  sense_multiplier * model->col_cost_[col]);

    double initial_assignment = 0.0;
    if (use_incumbent && std::isfinite(incumbent[col])) {
      initial_assignment = std::max(lower, std::min(upper, incumbent[col]));
    } else {
      if (std::isfinite(lower)) {
        initial_assignment = lower;
      } else if (std::isfinite(upper)) {
        initial_assignment = upper;
      }
    }
    col_value[col] = initial_assignment;
  }

  BeersSparseMatrix a_matrix;
  a_matrix.createRowwise(model->a_matrix_);

  for (BeersInt row = 0; row < model->num_row_; ++row) {
    bool hasFiniteLower = std::isfinite(model->row_lower_[row]);
    bool hasFiniteUpper = std::isfinite(model->row_upper_[row]);
    if (hasFiniteLower || hasFiniteUpper) {
      BeersInt row_num_nz = a_matrix.start_[row + 1] - a_matrix.start_[row];
      auto row_index = a_matrix.index_.data() + a_matrix.start_[row];
      auto row_value = a_matrix.value_.data() + a_matrix.start_[row];
      if (hasFiniteLower) {
        solver.addConstraint(external_feasibilityjump::RowType::Gte,
                             model->row_lower_[row], row_num_nz, row_index,
                             row_value, /* relax_continuous = */ 0);
      }
      if (hasFiniteUpper) {
        solver.addConstraint(external_feasibilityjump::RowType::Lte,
                             model->row_upper_[row], row_num_nz, row_index,
                             row_value, /* relax_continuous = */ 0);
      }
    }
  }

  const BeersInt nnz = a_matrix.numNz();
  const size_t kMaxTotalEffort = (size_t)nnz << 10;
  const size_t kMaxEffortSinceLastImprovement = (size_t)nnz << 8;

  auto fjControlCallback =
      [=, &col_value, &found_integer_feasible_solution,
       &objective_function_value](external_feasibilityjump::FJStatus status)
      -> external_feasibilityjump::CallbackControlFlow {
    if (status.solution != nullptr) {
      found_integer_feasible_solution = true;
      col_value = std::vector<double>(status.solution,
                                      status.solution + status.numVars);
      objective_function_value =
          model->offset_ + sense_multiplier * status.solutionObjectiveValue;
    }
    if (status.effortSinceLastImprovement > kMaxEffortSinceLastImprovement ||
        status.totalEffort > kMaxTotalEffort) {
      return external_feasibilityjump::CallbackControlFlow::Terminate;
    } else {
      return external_feasibilityjump::CallbackControlFlow::Continue;
    }
  };

  solver.solve(col_value.data(), fjControlCallback);

  if (found_integer_feasible_solution) {
    // Initial assignments that violate integrality or column bounds can lead to
    // infeasible results. Even if those initial assignments should not occur,
    // use trySolution rather than addIncumbent for an explicit check.
    trySolution(col_value, kSolutionSourceFeasibilityJump);
  }
  return BeersModelStatus::kNotset;
#endif
}
