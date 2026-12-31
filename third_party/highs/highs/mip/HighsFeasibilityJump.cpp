/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/bnb/BranchAndBoundData.h"
#include "mip/feasibilityjump.hh"
#include "util/HighsSparseMatrix.h"

HighsModelStatus BranchAndBoundData::feasibilityJump(TreeWorker& worker,
                                                     const HighsLp& lp) {
  const HighsLp* model = &lp;
  const bool leader_part = model != mipsolver.model_;
  const HighsLogOptions& log_options = mipsolver.options_mip_->log_options;
  double sense_multiplier = static_cast<double>(model->sense_);

#ifdef HIGHSINT64
  // TODO(BenChampion,9999-12-31): make FJ work with 64-bit HighsInt
  highsLogUser(log_options, HighsLogType::kInfo,
               "Feasibility Jump code isn't currently compatible "
               "with a 64-bit HighsInt: skipping Feasibility Jump\n");
  return HighsModelStatus::kNotset;
#else

  bool found_integer_feasible_solution = false;
  std::vector<double> col_value(model->num_col_, 0.0);
  double objective_function_value;

  const bool use_incumbent = !incumbent.empty() && !leader_part;

  // Configure Feasibility Jump and pass it the problem
  auto solver = external_feasibilityjump::FeasibilityJumpSolver(
      log_options,
      /* seed = */ mipsolver.options_mip_->random_seed,
      /* equalityTolerance = */ epsilon,
      /* violationTolerance = */ feastol);

  for (HighsInt col = 0; col < model->num_col_; ++col) {
    double lower = model->col_lower_[col];
    double upper = model->col_upper_[col];

    assert(model->integrality_[col] == HighsVarType::kContinuous ||
           model->integrality_[col] == HighsVarType::kInteger ||
           model->integrality_[col] == HighsVarType::kImplicitInteger);
    external_feasibilityjump::VarType fjVarType;
    if (model->integrality_[col] == HighsVarType::kContinuous) {
      fjVarType = external_feasibilityjump::VarType::Continuous;
    } else {
      fjVarType = external_feasibilityjump::VarType::Integer;
      lower = std::ceil(lower - feastol);
      upper = std::floor(upper + feastol);
    }

    const bool legal_bounds = lower <= upper && lower < kHighsInf &&
                              upper > -kHighsInf && !std::isnan(lower) &&
                              !std::isnan(upper);
    if (!legal_bounds) {
      highsLogUser(log_options, HighsLogType::kInfo,
                   "BranchAndBoundData::feasibilityJump() has detected "
                   "infeasible/illegal bounds [%g, %g] for "
                   "column %d: MIP is infeasible\n",
                   lower, upper, int(col));
      assert(legal_bounds);
      return HighsModelStatus::kInfeasible;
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

  HighsSparseMatrix a_matrix;
  a_matrix.createRowwise(model->a_matrix_);

  for (HighsInt row = 0; row < model->num_row_; ++row) {
    bool hasFiniteLower = std::isfinite(model->row_lower_[row]);
    bool hasFiniteUpper = std::isfinite(model->row_upper_[row]);
    if (hasFiniteLower || hasFiniteUpper) {
      HighsInt row_num_nz = a_matrix.start_[row + 1] - a_matrix.start_[row];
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

  const HighsInt nnz = a_matrix.numNz();
  const size_t kMaxTotalEffort = (size_t)nnz << 10;
  const size_t kMaxEffortSinceLastImprovement = (size_t)nnz << 8;
  // On the leader part of a pair model, at the root or in a sub-MIP of the
  // stock heuristics, a unit of the jump's effort (one matrix entry visited)
  // is one tick of the heuristic call's charge, and the call's cap or the time
  // limit ends the jump.
  const bool in_part = mipsolver.orig_model_->bilevel_.leader_part;
  const bool budgeted = leader_part || in_part;
  const double max_ticks = leader_part ? worker.heur_call_tick_cap
                           : in_part   ? mipsolver.jump_tick_cap
                                       : kHighsInf;
  size_t effort = 0;

  auto fjControlCallback =
      [=, &col_value, &found_integer_feasible_solution,
       &objective_function_value,
       &effort](external_feasibilityjump::FJStatus status)
      -> external_feasibilityjump::CallbackControlFlow {
    effort = status.totalEffort;
    if (status.solution != nullptr) {
      found_integer_feasible_solution = true;
      col_value = std::vector<double>(status.solution,
                                      status.solution + status.numVars);
      objective_function_value =
          model->offset_ + sense_multiplier * status.solutionObjectiveValue;
    }
    if (status.effortSinceLastImprovement > kMaxEffortSinceLastImprovement ||
        status.totalEffort > kMaxTotalEffort ||
        double(status.totalEffort) > max_ticks ||
        (budgeted && mipsolver.timer_.read() >=
                         mipsolver.options_mip_->time_limit)) {
      return external_feasibilityjump::CallbackControlFlow::Terminate;
    } else {
      return external_feasibilityjump::CallbackControlFlow::Continue;
    }
  };

  solver.solve(col_value.data(), fjControlCallback);
  if (leader_part) worker.bookHeurCallWork(double(effort));
  if (in_part) jump_ticks_ += double(effort);

  if (found_integer_feasible_solution) {
    // Initial assignments that violate integrality or column bounds can lead to
    // infeasible results. Even if those initial assignments should not occur,
    // use trySolution rather than addIncumbent for an explicit check.
    if (leader_part)
      relaxation_point_.offer(col_value,
                              objective_function_value - model->offset_);
    else
      trySolution(col_value, kSolutionSourceFeasibilityJump);
  }
  return HighsModelStatus::kNotset;
#endif
}
