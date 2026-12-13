/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file ipm/IpxWrapper.cpp
 * @brief
 * @author Julian Hall, Ivet Galabova and Michael Feldmeier
 */
#include "ipm/IpxWrapper.h"

#include <cassert>

#include "lp_data/BeersOptions.h"
#include "lp_data/BeersSolution.h"

using std::min;

BeersStatus solveLpIpx(BeersLpSolverObject& solver_object) {
  return solveLpIpx(solver_object.options_, solver_object.timer_,
                    solver_object.lp_, solver_object.basis_,
                    solver_object.solution_, solver_object.model_status_,
                    solver_object.beers_info_, solver_object.callback_);
}

BeersStatus solveLpIpx(const BeersOptions& options, BeersTimer& timer,
                       const BeersLp& lp, BeersBasis& beers_basis,
                       BeersSolution& beers_solution,
                       BeersModelStatus& model_status, BeersInfo& beers_info,
                       BeersCallback& callback) {
  // Use IPX to try to solve the LP
  //
  // Can return BeersModelStatus (BeersStatus) values:
  //
  // 1. kSolveError (kError) if various unlikely solution errors occur
  //
  // 2. kTimeLimit (kWarning) if time limit is reached
  //
  // 3. kIterationLimit (kWarning) if iteration limit is reached
  //
  // 4. kUnknown (kWarning) if IPM makes no progress or if
  // IPM/crossover are imprecise
  //
  // 5. kInfeasible (kOk) if IPM identifies primal infeasibility
  //
  // 6. kUnboundedOrInfeasible (kOk) if IPM identifies dual
  // infeasibility
  //
  // kOptimal (kOk) if IPM/crossover identify optimality
  //
  // With a non-error return, if just IPM has been run then a
  // non-vertex primal solution is obtained; if crossover has been run
  // then a basis and primal+dual solution are obtained.
  //
  //
  // Indicate that there is no valid primal solution, dual solution or basis
  beers_basis.valid = false;
  beers_solution.value_valid = false;
  beers_solution.dual_valid = false;
  // Indicate that no imprecise solution has (yet) been found
  resetModelStatusAndBeersInfo(model_status, beers_info);
  // Create the LpSolver instance
  ipx::LpSolver lps;
  // Use the current HiGHS time as an offset for the lps.control_
  // elapsed time
  lps.setTimerOffset(timer.read());

  // Set IPX parameters
  //
  // Cannot set internal IPX parameters directly since they are
  // private, so create instance of parameters
  ipx::Parameters parameters;
  // Set IPX parameters from options
  //
  // Set display according to output
  parameters.display = 1;
  if (!options.output_flag | !options.log_to_console) parameters.display = 0;
  // Modify parameters.debug according to log_dev_level
  parameters.debug = 0;
  if (options.log_dev_level == kBeersLogDevLevelDetailed) {
    // Default options.log_dev_level setting is kBeersLogDevLevelNone, yielding
    // default setting debug = 0
    parameters.debug = 0;
  } else if (options.log_dev_level == kBeersLogDevLevelInfo) {
    parameters.debug = 2;
  } else if (options.log_dev_level == kBeersLogDevLevelVerbose) {
    parameters.debug = 4;
  }
  parameters.beers_logging = true;
  parameters.timeless_log = options.timeless_log;
  // Use this to change print_interval from default value (5s) to
  // other value for debugging
  //
  //  parameters.print_interval = 1e-4;
  parameters.log_options = &options.log_options;
  // Just test feasibility and optimality tolerances for now
  // ToDo Set more parameters
  //
  // Translate dualization option
  //
  // parameters.dualize = -2 => Possibly dualize - Filippo style
  // parameters.dualize = -1 => Possibly dualize - Lukas style
  // parameters.dualize = 0 => No dualization
  // parameters.dualize = 1 => Perform dualization
  if (options.ipx_dualize_strategy == kIpxDualizeStrategyOn) {
    parameters.dualize = 1;
  } else if (options.ipx_dualize_strategy == kIpxDualizeStrategyOff) {
    parameters.dualize = 0;
  } else if (options.ipx_dualize_strategy == kIpxDualizeStrategyLukas) {
    parameters.dualize = -1;
  } else if (options.ipx_dualize_strategy == kIpxDualizeStrategyFilippo) {
    parameters.dualize = -2;
  } else {
    assert(111 == 222);
  }

  parameters.ipm_feasibility_tol = min(options.primal_feasibility_tolerance,
                                       options.dual_feasibility_tolerance);
  parameters.ipm_optimality_tol = options.ipm_optimality_tolerance;
  parameters.start_crossover_tol = options.start_crossover_tolerance;

  if (options.kkt_tolerance != kDefaultKktTolerance) {
    parameters.ipm_feasibility_tol = options.kkt_tolerance;
    parameters.ipm_optimality_tol = 1e-1 * options.kkt_tolerance;
    parameters.start_crossover_tol = 1e-1 * options.kkt_tolerance;
  }

  parameters.analyse_basis_data =
      kBeersAnalysisLevelNlaData & options.beers_analysis_level;
  // Now that the lps.control_ elapsed time includes the HiGHS time,
  // can use the HiGHS time limit
  parameters.time_limit = options.time_limit;
  parameters.ipm_maxiter =
      options.ipm_iteration_limit - beers_info.ipm_iteration_count;
  // Determine if crossover is to be run or not
  //
  // When doing analytic centring calculations, crossover must not be
  // run
  if (options.run_centring) {
    parameters.run_crossover = 0;
  } else if (options.run_crossover == kBeersOnString) {
    parameters.run_crossover = 1;
  } else if (options.run_crossover == kBeersOffString) {
    parameters.run_crossover = 0;
  } else {
    assert(options.run_crossover == kBeersChooseString);
    parameters.run_crossover = -1;
  }
  if (!parameters.run_crossover) {
    // If crossover is sure not to be run, then set crossover_start_ to
    // -1 so that IPX can terminate according to its feasibility and
    // optimality tolerances
    parameters.start_crossover_tol = -1;
  }

  parameters.run_centring = options.run_centring ? 1 : 0;
  parameters.max_centring_steps = options.max_centring_steps;
  parameters.centring_ratio_tolerance = options.centring_ratio_tolerance;

  // Set the internal IPX parameters
  lps.SetParameters(parameters);

  // Set pointer to any callback
  lps.SetCallback(&callback);

  ipx::Int num_col, num_row;
  double offset;
  std::vector<ipx::Int> Ap, Ai;
  std::vector<double> objective, col_lb, col_ub, Av, rhs;
  std::vector<char> constraint_type;
  fillInIpxData(lp, num_col, num_row, offset, objective, col_lb, col_ub, Ap, Ai,
                Av, rhs, constraint_type);
  beersLogUser(options.log_options, BeersLogType::kInfo,
               "IPX model has %" BEERSINT_FORMAT " rows, %" BEERSINT_FORMAT
               " columns and %" BEERSINT_FORMAT " nonzeros\n",
               num_row, num_col, Ap[num_col]);

  ipx::Int load_status = lps.LoadModel(
      num_col, offset, objective.data(), col_lb.data(), col_ub.data(), num_row,
      Ap.data(), Ai.data(), Av.data(), rhs.data(), constraint_type.data());

  if (load_status) {
    model_status = BeersModelStatus::kSolveError;
    return BeersStatus::kError;
  }

  // Use IPX to solve the LP!
  ipx::Int solve_status = lps.Solve();

  const bool report_solve_data =
      kBeersAnalysisLevelSolverSummaryData & options.beers_analysis_level;
  // Get solver and solution information.
  // Struct ipx_info defined in ipx/ipx_info.h
  const ipx::Info ipx_info = lps.GetInfo();
  if (report_solve_data) reportSolveData(options.log_options, ipx_info);
  beers_info.ipm_iteration_count += (BeersInt)ipx_info.iter;
  beers_info.crossover_iteration_count += (BeersInt)ipx_info.updates_crossover;
  // Record the outcome of any centring, since the model status only
  // indicates whether the LP is solved. Centring is not tried if the
  // IPM stops before reaching optimality
  beers_info.centring_status =
      !ipx_info.centring_tried    ? kCentringStatusNone
      : ipx_info.centring_success ? kCentringStatusSuccess
                                  : kCentringStatusFailed;

  // If not solved...
  if (solve_status != IPX_STATUS_solved) {
    const BeersStatus solve_return_status =
        reportIpxSolveStatus(options, solve_status, ipx_info.errflag);
    // Return error if IPX solve error has occurred
    if (solve_return_status == BeersStatus::kError) {
      model_status = BeersModelStatus::kSolveError;
      return BeersStatus::kError;
    }
  }
  bool ipm_status = true;
  const BeersStatus ipm_return_status =
      reportIpxIpmCrossoverStatus(options, ipx_info.status_ipm, ipm_status);
  ipm_status = false;
  const BeersStatus crossover_return_status = reportIpxIpmCrossoverStatus(
      options, ipx_info.status_crossover, ipm_status);
  // Return error if IPX IPM or crossover error has occurred
  if (ipm_return_status == BeersStatus::kError ||
      crossover_return_status == BeersStatus::kError) {
    model_status = BeersModelStatus::kSolveError;
    return BeersStatus::kError;
  }
  // Should only reach here if Solve() returned IPX_STATUS_solved or
  // IPX_STATUS_stopped
  if (ipxStatusError(
          solve_status != IPX_STATUS_solved &&
              solve_status != IPX_STATUS_stopped,
          options, "Ipx",
          "solve_status should be solved or stopped here but value is",
          (int)solve_status))
    return BeersStatus::kError;

  // Only error returns so far
  //

  if (solve_status == IPX_STATUS_stopped) {
    // IPX stopped, so there's certainly no basic solution. Get the
    // non-vertex solution, though. This needs the model status to
    // know whether to worry about dual infeasibilities.
    const BeersModelStatus local_model_status = BeersModelStatus::kUnknown;
    getBeersNonVertexSolution(options, lp, num_col, num_row, rhs,
                              constraint_type, lps, local_model_status,
                              beers_solution);
    //
    // Look at the reason why IPX stopped
    //
    // Return error if stopped status settings occur that JAJH doesn't
    // think should happen
    //
    //==============
    // For crossover
    //==============
    if (illegalIpxStoppedCrossoverStatus(ipx_info, options))
      return BeersStatus::kError;
    // Can stop and reach time limit
    if (ipx_info.status_crossover == IPX_STATUS_time_limit) {
      model_status = BeersModelStatus::kTimeLimit;
      return BeersStatus::kWarning;
    }
    //========
    // For IPM
    //========
    //
    // Note that IPX can stop with IPM optimal, imprecise,
    // primal_infeas or dual_infeas, due to crossover stopping with
    // time limit, and this is why crossover returns are tested first
    if (illegalIpxStoppedIpmStatus(ipx_info, options))
      return BeersStatus::kError;
    // Can stop with user interrupt
    // Can stop with time limit
    // Can stop with iter limit
    // Can stop with no progress
    if (ipx_info.status_ipm == IPX_STATUS_user_interrupt) {
      model_status = BeersModelStatus::kInterrupt;
      return BeersStatus::kWarning;
    } else if (ipx_info.status_ipm == IPX_STATUS_time_limit) {
      model_status = BeersModelStatus::kTimeLimit;
      return BeersStatus::kWarning;
    } else if (ipx_info.status_ipm == IPX_STATUS_iter_limit) {
      model_status = BeersModelStatus::kIterationLimit;
      return BeersStatus::kWarning;
    } else {
      assert(ipx_info.status_ipm == IPX_STATUS_no_progress);
      reportIpmNoProgress(options, ipx_info);
      model_status = BeersModelStatus::kUnknown;
      return BeersStatus::kWarning;
    }
  }
  // Should only reach here if Solve() returned IPX_STATUS_solved
  if (ipxStatusError(solve_status != IPX_STATUS_solved, options, "Ipx",
                     "solve_status should be solved here but value is",
                     (int)solve_status))
    return BeersStatus::kError;
  // Return error if solved status settings occur that JAJH doesn't
  // think should happen
  if (illegalIpxSolvedStatus(ipx_info, options)) return BeersStatus::kError;
  //==============
  // For crossover
  //==============
  // Can be not run
  // Can solve and be optimal
  // Can solve and be imprecise
  //========
  // For IPM
  //========
  // Can solve and be optimal
  // Can solve and be imprecise
  // Can solve and be primal_infeas
  // Can solve and be dual_infeas
  if (ipx_info.status_ipm == IPX_STATUS_primal_infeas ||
      ipx_info.status_ipm == IPX_STATUS_dual_infeas) {
    // IPM identified primal or dual infeasibility: crossover will not
    // have run, so get the non-vertex solution and return
    if (ipx_info.status_ipm == IPX_STATUS_primal_infeas) {
      model_status = BeersModelStatus::kInfeasible;
    } else if (ipx_info.status_ipm == IPX_STATUS_dual_infeas) {
      model_status = BeersModelStatus::kUnboundedOrInfeasible;
    }
    getBeersNonVertexSolution(options, lp, num_col, num_row, rhs,
                              constraint_type, lps, model_status,
                              beers_solution);
    return BeersStatus::kOk;
  }

  // Should only reach here if IPM is optimal or imprecise
  if (ipxStatusError(ipx_info.status_ipm != IPX_STATUS_optimal &&
                         ipx_info.status_ipm != IPX_STATUS_imprecise,
                     options, "Ipx",
                     "ipm status should be not run, optimal or imprecise "
                     "but value is",
                     (int)ipx_info.status_ipm))
    return BeersStatus::kError;

  // Should only reach here if crossover is not run, optimal or imprecise
  if (ipxStatusError(ipx_info.status_crossover != IPX_STATUS_not_run &&
                         ipx_info.status_crossover != IPX_STATUS_optimal &&
                         ipx_info.status_crossover != IPX_STATUS_imprecise,
                     options, "Ipx",
                     "crossover status should be not run, optimal or imprecise "
                     "but value is",
                     (int)ipx_info.status_crossover))
    return BeersStatus::kError;

  // Basic solution depends on crossover being run
  const bool have_basic_solution =
      ipx_info.status_crossover != IPX_STATUS_not_run;
  // Both crossover and IPM can be imprecise
  const bool imprecise_solution =
      ipx_info.status_crossover == IPX_STATUS_imprecise ||
      ipx_info.status_ipm == IPX_STATUS_imprecise;
  if (have_basic_solution) {
    IpxSolution ipx_solution;
    ipx_solution.num_col = num_col;
    ipx_solution.num_row = num_row;
    ipx_solution.ipx_col_value.resize(num_col);
    ipx_solution.ipx_row_value.resize(num_row);
    ipx_solution.ipx_col_dual.resize(num_col);
    ipx_solution.ipx_row_dual.resize(num_row);
    ipx_solution.ipx_row_status.resize(num_row);
    ipx_solution.ipx_col_status.resize(num_col);
    ipx::Int errflag = lps.GetBasicSolution(
        ipx_solution.ipx_col_value.data(), ipx_solution.ipx_row_value.data(),
        ipx_solution.ipx_row_dual.data(), ipx_solution.ipx_col_dual.data(),
        ipx_solution.ipx_row_status.data(), ipx_solution.ipx_col_status.data());
    if (errflag != 0) {
      beersLogUser(options.log_options, BeersLogType::kError,
                   "IPX crossover getting basic solution: flag = %d\n",
                   (int)errflag);
      return BeersStatus::kError;
    }
    // Convert the IPX basic solution to a HiGHS basic solution
    BeersStatus status = ipxBasicSolutionToBeersBasicSolution(
        options.log_options, lp, rhs, constraint_type, ipx_solution,
        beers_basis, beers_solution);
    if (status != BeersStatus::kOk) {
      beersLogUser(
          options.log_options, BeersLogType::kError,
          "Failed to convert IPX basic solution to Highs basic solution\n");
      return BeersStatus::kError;
    }

  } else {
    // No basic solution, so get a non-vertex HiGHS solution. This
    // needs the model status to know whether to worry about dual
    // infeasibilities.
    const BeersModelStatus local_model_status =
        imprecise_solution ? BeersModelStatus::kUnknown
                           : BeersModelStatus::kOptimal;
    getBeersNonVertexSolution(options, lp, num_col, num_row, rhs,
                              constraint_type, lps, local_model_status,
                              beers_solution);
    assert(!beers_basis.valid);
  }
  beers_info.basis_validity =
      beers_basis.valid ? kBasisValidityValid : kBasisValidityInvalid;
  BeersStatus return_status;
  if (imprecise_solution) {
    model_status = BeersModelStatus::kUnknown;
    return_status = BeersStatus::kWarning;
  } else {
    model_status = BeersModelStatus::kOptimal;
    return_status = BeersStatus::kOk;
  }
  return return_status;
}

void fillInIpxData(const BeersLp& lp, ipx::Int& num_col, ipx::Int& num_row,
                   double& offset, std::vector<double>& obj,
                   std::vector<double>& col_lb, std::vector<double>& col_ub,
                   std::vector<ipx::Int>& Ap, std::vector<ipx::Int>& Ai,
                   std::vector<double>& Ax, std::vector<double>& rhs,
                   std::vector<char>& constraint_type) {
  num_col = lp.num_col_;
  num_row = lp.num_row_;

  // For each row with both a lower and an upper bound introduce one new column
  // so num_col may increase. Ignore each free row so num_row may decrease.
  // lba <= a'x <= uba becomes
  // a'x-s = 0 and lba <= s <= uba.

  // For each row with bounds on both sides introduce explicit slack and
  // transfer bounds.
  assert((BeersInt)lp.row_lower_.size() == num_row);
  assert((BeersInt)lp.row_upper_.size() == num_row);

  std::vector<BeersInt> general_bounded_rows;
  std::vector<BeersInt> free_rows;

  for (BeersInt row = 0; row < num_row; row++)
    if (lp.row_lower_[row] < lp.row_upper_[row] &&
        lp.row_lower_[row] > -kBeersInf && lp.row_upper_[row] < kBeersInf)
      general_bounded_rows.push_back(row);
    else if (lp.row_lower_[row] <= -kBeersInf &&
             lp.row_upper_[row] >= kBeersInf)
      free_rows.push_back(row);

  const BeersInt num_slack = general_bounded_rows.size();

  fillInRhsAndConstraints(lp, rhs, constraint_type);

  std::vector<BeersInt> reduced_rowmap(lp.num_row_, -1);
  if (free_rows.size() > 0) {
    BeersInt counter = 0;
    BeersInt findex = 0;
    const BeersInt free_rows_size = static_cast<BeersInt>(free_rows.size());
    for (BeersInt row = 0; row < lp.num_row_; row++) {
      if (findex < free_rows_size && free_rows[findex] == row) {
        findex++;
        continue;
      } else {
        reduced_rowmap[row] = counter;
        counter++;
      }
    }
  } else {
    for (BeersInt k = 0; k < lp.num_row_; k++) reduced_rowmap[k] = k;
  }
  num_row -= free_rows.size();
  num_col += num_slack;

  std::vector<BeersInt> sizes(num_col, 0);

  for (BeersInt col = 0; col < lp.num_col_; col++)
    for (BeersInt k = lp.a_matrix_.start_[col];
         k < lp.a_matrix_.start_[col + 1]; k++) {
      BeersInt row = lp.a_matrix_.index_[k];
      if (lp.row_lower_[row] > -kBeersInf || lp.row_upper_[row] < kBeersInf)
        sizes[col]++;
    }
  // Copy Astart and Aindex to ipx::Int array.
  BeersInt nnz = lp.a_matrix_.index_.size();
  Ap.resize(num_col + 1);
  Ai.reserve(nnz + num_slack);
  Ax.reserve(nnz + num_slack);

  // Set starting points of original and newly introduced columns.
  Ap[0] = 0;
  for (BeersInt col = 0; col < lp.num_col_; col++) {
    Ap[col + 1] = Ap[col] + sizes[col];
  }
  for (BeersInt col = lp.num_col_; col < (BeersInt)num_col; col++) {
    Ap[col + 1] = Ap[col] + 1;
  }
  for (BeersInt k = 0; k < nnz; k++) {
    BeersInt row = lp.a_matrix_.index_[k];
    if (lp.row_lower_[row] > -kBeersInf || lp.row_upper_[row] < kBeersInf) {
      Ai.push_back(reduced_rowmap[lp.a_matrix_.index_[k]]);
      Ax.push_back(lp.a_matrix_.value_[k]);
    }
  }

  for (BeersInt k = 0; k < num_slack; k++) {
    Ai.push_back((ipx::Int)reduced_rowmap[general_bounded_rows[k]]);
    Ax.push_back(-1);
  }

  // Column bound vectors.
  col_lb.resize(num_col);
  col_ub.resize(num_col);
  for (BeersInt col = 0; col < lp.num_col_; col++) {
    if (lp.col_lower_[col] <= -kBeersInf)
      col_lb[col] = -INFINITY;
    else
      col_lb[col] = lp.col_lower_[col];

    if (lp.col_upper_[col] >= kBeersInf)
      col_ub[col] = INFINITY;
    else
      col_ub[col] = lp.col_upper_[col];
  }
  for (BeersInt slack = 0; slack < num_slack; slack++) {
    const int row = general_bounded_rows[slack];
    col_lb[lp.num_col_ + slack] = lp.row_lower_[row];
    col_ub[lp.num_col_ + slack] = lp.row_upper_[row];
  }

  offset = BeersInt(lp.sense_) * lp.offset_;
  obj.resize(num_col);
  for (BeersInt col = 0; col < lp.num_col_; col++) {
    obj[col] = (BeersInt)lp.sense_ * lp.col_cost_[col];
  }
}

void fillInRhsAndConstraints(const BeersLp& lp, std::vector<double>& rhs,
                             std::vector<char>& constraint_type) {
  // For each row except free rows add entry to char array and set up rhs
  // vector

  const BeersInt num_row = lp.num_row_;

  rhs.reserve(num_row);
  constraint_type.reserve(num_row);

  for (int row = 0; row < num_row; row++) {
    if (lp.row_lower_[row] > -kBeersInf && lp.row_upper_[row] >= kBeersInf) {
      rhs.push_back(lp.row_lower_[row]);
      constraint_type.push_back('>');
    } else if (lp.row_lower_[row] <= -kBeersInf &&
               lp.row_upper_[row] < kBeersInf) {
      rhs.push_back(lp.row_upper_[row]);
      constraint_type.push_back('<');
    } else if (lp.row_lower_[row] == lp.row_upper_[row]) {
      rhs.push_back(lp.row_upper_[row]);
      constraint_type.push_back('=');
    } else if (lp.row_lower_[row] > -kBeersInf &&
               lp.row_upper_[row] < kBeersInf) {
      // general bounded
      rhs.push_back(0);
      constraint_type.push_back('=');
    }
  }
}

BeersStatus reportIpxSolveStatus(const BeersOptions& options,
                                 const ipx::Int solve_status,
                                 const ipx::Int error_flag) {
  if (solve_status == IPX_STATUS_solved) {
    beersLogUser(options.log_options, BeersLogType::kInfo, "Ipx: Solved\n");
    return BeersStatus::kOk;
  } else if (solve_status == IPX_STATUS_stopped) {
    beersLogUser(options.log_options, BeersLogType::kWarning, "Ipx: Stopped\n");
    return BeersStatus::kWarning;
    // Remaining cases are errors so drop through to return BeersStatus::kError;
  } else if (solve_status == IPX_STATUS_no_model) {
    if (error_flag == IPX_ERROR_argument_null) {
      beersLogUser(options.log_options, BeersLogType::kError,
                   "Ipx: Invalid input - argument_null\n");
    } else if (error_flag == IPX_ERROR_invalid_dimension) {
      beersLogUser(options.log_options, BeersLogType::kError,
                   "Ipx: Invalid input - invalid dimension\n");
    } else if (error_flag == IPX_ERROR_invalid_matrix) {
      beersLogUser(options.log_options, BeersLogType::kError,
                   "Ipx: Invalid input - invalid matrix\n");
    } else if (error_flag == IPX_ERROR_invalid_vector) {
      beersLogUser(options.log_options, BeersLogType::kError,
                   "Ipx: Invalid input - invalid vector\n");
    } else if (error_flag == IPX_ERROR_invalid_basis) {
      beersLogUser(options.log_options, BeersLogType::kError,
                   "Ipx: Invalid input - invalid basis\n");
    } else {
      beersLogUser(options.log_options, BeersLogType::kError,
                   "Ipx: Invalid input - unrecognised error\n");
    }
  } else if (solve_status == IPX_STATUS_out_of_memory) {
    beersLogUser(options.log_options, BeersLogType::kError,
                 "Ipx: Out of memory\n");
  } else if (solve_status == IPX_STATUS_internal_error) {
    beersLogUser(options.log_options, BeersLogType::kError,
                 "Ipx: Internal error %" BEERSINT_FORMAT "\n", (int)error_flag);
  } else {
    beersLogUser(options.log_options, BeersLogType::kError,
                 "Ipx: unrecognised solve status = %" BEERSINT_FORMAT "\n",
                 (int)solve_status);
  }
  return BeersStatus::kError;
}

BeersStatus reportIpxIpmCrossoverStatus(const BeersOptions& options,
                                        const ipx::Int status,
                                        const bool ipm_status) {
  std::string method_name;
  if (ipm_status)
    method_name = "IPM      ";
  else
    method_name = "Crossover";
  if (status == IPX_STATUS_not_run) {
    if (ipm_status || options.run_crossover == kBeersOnString) {
      // Warn if method not run is IPM or method not run is crossover
      // and run_crossover option is "on"
      beersLogUser(options.log_options, BeersLogType::kWarning,
                   "Ipx: %s not run\n", method_name.c_str());
      return BeersStatus::kWarning;
    }
    // OK if method not run is crossover and run_crossover option is
    // not "on"
    return BeersStatus::kOk;
  } else if (status == IPX_STATUS_optimal) {
    beersLogUser(options.log_options, BeersLogType::kInfo, "Ipx: %s optimal\n",
                 method_name.c_str());
    return BeersStatus::kOk;
  } else if (status == IPX_STATUS_imprecise) {
    beersLogUser(options.log_options, BeersLogType::kWarning,
                 "Ipx: %s imprecise\n", method_name.c_str());
    return BeersStatus::kWarning;
  } else if (status == IPX_STATUS_primal_infeas) {
    beersLogUser(options.log_options, BeersLogType::kWarning,
                 "Ipx: %s primal infeasible\n", method_name.c_str());
    return BeersStatus::kWarning;
  } else if (status == IPX_STATUS_dual_infeas) {
    beersLogUser(options.log_options, BeersLogType::kWarning,
                 "Ipx: %s dual infeasible\n", method_name.c_str());
    return BeersStatus::kWarning;
  } else if (status == IPX_STATUS_user_interrupt) {
    beersLogUser(options.log_options, BeersLogType::kWarning,
                 "Ipx: %s user interrupt\n", method_name.c_str());
    return BeersStatus::kOk;
  } else if (status == IPX_STATUS_time_limit) {
    beersLogUser(options.log_options, BeersLogType::kWarning,
                 "Ipx: %s reached time limit\n", method_name.c_str());
    return BeersStatus::kWarning;
  } else if (status == IPX_STATUS_iter_limit) {
    beersLogUser(options.log_options, BeersLogType::kWarning,
                 "Ipx: %s reached iteration limit\n", method_name.c_str());
    return BeersStatus::kWarning;
  } else if (status == IPX_STATUS_no_progress) {
    beersLogUser(options.log_options, BeersLogType::kWarning,
                 "Ipx: %s no progress\n", method_name.c_str());
    return BeersStatus::kWarning;
  } else if (status == IPX_STATUS_failed) {
    beersLogUser(options.log_options, BeersLogType::kError, "Ipx: %s failed\n",
                 method_name.c_str());
    return BeersStatus::kError;
  } else if (status == IPX_STATUS_debug) {
    beersLogUser(options.log_options, BeersLogType::kError, "Ipx: %s debug\n",
                 method_name.c_str());
    return BeersStatus::kError;
  } else {
    beersLogUser(options.log_options, BeersLogType::kError,
                 "Ipx: %s unrecognised status\n", method_name.c_str());
    return BeersStatus::kError;
  }
  return BeersStatus::kError;
}

bool ipxStatusError(const bool status_error, const BeersOptions& options,
                    const std::string& solver, const std::string& message,
                    const int value) {
  if (status_error) {
    if (value < 0) {
      beersLogUser(options.log_options, BeersLogType::kError, "%s: %s\n",
                   solver.c_str(), message.c_str());
    } else {
      beersLogUser(options.log_options, BeersLogType::kError, "%s: %s %d\n",
                   solver.c_str(), message.c_str(), value);
    }
    fflush(NULL);
  }
  assert(!status_error);
  return status_error;
}

bool illegalIpxSolvedStatus(const ipx::Info& ipx_info,
                            const BeersOptions& options) {
  bool found_illegal_status = false;
  //========
  // For IPX
  //========
  // Can solve and be optimal
  // Can solve and be imprecise
  // Can solve and be primal_infeas
  // Can solve and be dual_infeas
  // Cannot solve and reach time limit
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_ipm == IPX_STATUS_time_limit, options,
                     "Ipx",
                     "solved  status_ipm should not be IPX_STATUS_time_limit");
  // Cannot solve and reach iteration limit
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_ipm == IPX_STATUS_iter_limit, options,
                     "Ipx",
                     "solved  status_ipm should not be IPX_STATUS_iter_limit");
  // Cannot solve and make no progress
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_ipm == IPX_STATUS_no_progress, options,
                     "Ipx",
                     "solved  status_ipm should not be IPX_STATUS_no_progress");
  // Cannot solve and failed
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_ipm == IPX_STATUS_failed, options, "Ipx",
                     "solved  status_ipm should not be IPX_STATUS_failed");
  // Cannot solve and debug
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_ipm == IPX_STATUS_debug, options, "Ipx",
                     "solved  status_ipm should not be IPX_STATUS_debug");
  //==============
  // For crossover
  //==============
  // Can solve and be optimal
  // Can solve and be imprecise
  // Cannot solve with primal infeasibility
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_primal_infeas, options, "Ipx",
          "solved  status_crossover should not be IPX_STATUS_primal_infeas");
  // Cannot solve with dual infeasibility
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_dual_infeas, options, "Ipx",
          "solved  status_crossover should not be IPX_STATUS_dual_infeas");
  // Cannot solve and reach time limit
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_time_limit, options, "Ipx",
          "solved  status_crossover should not be IPX_STATUS_time_limit");
  // Cannot solve and reach time limit
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_iter_limit, options, "Ipx",
          "solved  status_crossover should not be IPX_STATUS_iter_limit");
  // Cannot solve and make no progress
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_no_progress, options, "Ipx",
          "solved  status_crossover should not be IPX_STATUS_no_progress");
  // Cannot solve and failed
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_failed, options, "Ipx",
          "solved  status_crossover should not be IPX_STATUS_failed");
  // Cannot solve and debug
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_crossover == IPX_STATUS_debug, options,
                     "Ipx",
                     "solved  status_crossover should not be IPX_STATUS_debug");
  return found_illegal_status;
}

bool illegalIpxStoppedIpmStatus(const ipx::Info& ipx_info,
                                const BeersOptions& options) {
  bool found_illegal_status = false;
  // Cannot stop and be optimal
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_ipm == IPX_STATUS_optimal, options, "Ipx",
                     "stopped status_ipm should not be IPX_STATUS_optimal");
  // Cannot stop and be imprecise
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_ipm == IPX_STATUS_imprecise, options,
                     "Ipx",
                     "stopped status_ipm should not be IPX_STATUS_imprecise");
  // Cannot stop with primal infeasibility
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_ipm == IPX_STATUS_primal_infeas, options, "Ipx",
          "stopped status_ipm should not be IPX_STATUS_primal_infeas");
  // Cannot stop with dual infeasibility
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_ipm == IPX_STATUS_dual_infeas, options,
                     "Ipx",
                     "stopped status_ipm should not be IPX_STATUS_dual_infeas");
  // Can stop with time limit
  // Can stop with iter limit
  // Can stop with no progress
  // Cannot stop and failed - should be error return earlier
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_ipm == IPX_STATUS_failed, options, "Ipx",
                     "stopped status_ipm should not be IPX_STATUS_failed");
  // Cannot stop and debug - should be error return earlier
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_ipm == IPX_STATUS_debug, options, "Ipx",
                     "stopped status_ipm should not be IPX_STATUS_debug");
  return found_illegal_status;
}

bool illegalIpxStoppedCrossoverStatus(const ipx::Info& ipx_info,
                                      const BeersOptions& options) {
  bool found_illegal_status = false;
  // Cannot stop and be optimal
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_optimal, options, "Ipx",
          "stopped status_crossover should not be IPX_STATUS_optimal");
  // Cannot stop and be imprecise
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_imprecise, options, "Ipx",
          "stopped status_crossover should not be IPX_STATUS_imprecise");
  // Cannot stop with primal infeasibility
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_primal_infeas, options, "Ipx",
          "stopped status_crossover should not be IPX_STATUS_primal_infeas");
  // Cannot stop with dual infeasibility
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_dual_infeas, options, "Ipx",
          "stopped status_crossover should not be IPX_STATUS_dual_infeas");
  // Cannot stop and reach iteration limit
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_iter_limit, options, "Ipx",
          "stopped status_crossover should not be IPX_STATUS_iter_limit");
  // Can stop and reach time limit
  // Cannot stop with no_progress
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_no_progress, options, "Ipx",
          "stopped status_crossover should not be IPX_STATUS_no_progress");
  // Cannot stop and failed - should be error return earlier
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(
          ipx_info.status_crossover == IPX_STATUS_failed, options, "Ipx",
          "stopped status_crossover should not be IPX_STATUS_failed");
  // Cannot stop and debug - should be error return earlier
  found_illegal_status =
      found_illegal_status ||
      ipxStatusError(ipx_info.status_crossover == IPX_STATUS_debug, options,
                     "Ipx",
                     "stopped status_crossover should not be IPX_STATUS_debug");
  return found_illegal_status;
}

void reportIpmNoProgress(const BeersOptions& options,
                         const ipx::Info& ipx_info) {
  beersLogUser(options.log_options, BeersLogType::kWarning,
               "No progress: primal objective value       = %11.4g\n",
               ipx_info.pobjval);
  beersLogUser(options.log_options, BeersLogType::kWarning,
               "No progress: max absolute primal residual = %11.4g\n",
               ipx_info.abs_presidual);
  beersLogUser(options.log_options, BeersLogType::kWarning,
               "No progress: max absolute   dual residual = %11.4g\n",
               ipx_info.abs_dresidual);
}

void getBeersNonVertexSolution(const BeersOptions& options, const BeersLp& lp,
                               const ipx::Int num_col, const ipx::Int num_row,
                               const std::vector<double>& rhs,
                               const std::vector<char>& constraint_type,
                               const ipx::LpSolver& lps,
                               const BeersModelStatus model_status,
                               BeersSolution& beers_solution) {
  // Get the interior solution (available if IPM was started).
  // GetInteriorSolution() returns the final IPM iterate, regardless if the
  // IPM terminated successfully or not. (Only in case of out-of-memory no
  // solution exists.)
  std::vector<double> x(num_col);
  std::vector<double> xl(num_col);
  std::vector<double> xu(num_col);
  std::vector<double> zl(num_col);
  std::vector<double> zu(num_col);
  std::vector<double> slack(num_row);
  std::vector<double> y(num_row);

  lps.GetInteriorSolution(x.data(), xl.data(), xu.data(), slack.data(),
                          y.data(), zl.data(), zu.data());

  ipxSolutionToBeersSolution(options, lp, rhs, constraint_type, num_col,
                             num_row, x, slack, y, zl, zu, beers_solution);
}

void reportSolveData(const BeersLogOptions& log_options,
                     const ipx::Info& ipx_info) {
  beersLogDev(log_options, BeersLogType::kInfo, "\nIPX Solve data\n");
  beersLogDev(log_options, BeersLogType::kInfo, "    IPX       status = %4d\n",
              (int)ipx_info.status);
  beersLogDev(log_options, BeersLogType::kInfo, "    IPM       status = %4d\n",
              (int)ipx_info.status_ipm);
  beersLogDev(log_options, BeersLogType::kInfo, "    Crossover status = %4d\n",
              (int)ipx_info.status_crossover);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    IPX errflag      = %4d\n\n", (int)ipx_info.errflag);

  beersLogDev(log_options, BeersLogType::kInfo, "    LP variables   = %8d\n",
              (int)ipx_info.num_var);
  beersLogDev(log_options, BeersLogType::kInfo, "    LP constraints = %8d\n",
              (int)ipx_info.num_constr);
  beersLogDev(log_options, BeersLogType::kInfo, "    LP entries     = %8d\n\n",
              (int)ipx_info.num_entries);

  beersLogDev(log_options, BeersLogType::kInfo, "    Solver columns = %8d\n",
              (int)ipx_info.num_cols_solver);
  beersLogDev(log_options, BeersLogType::kInfo, "    Solver rows    = %8d\n",
              (int)ipx_info.num_rows_solver);
  beersLogDev(log_options, BeersLogType::kInfo, "    Solver entries = %8d\n\n",
              (int)ipx_info.num_entries_solver);

  beersLogDev(log_options, BeersLogType::kInfo, "    Dualized = %d\n",
              (int)ipx_info.dualized);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Number of dense columns detected = %d\n\n",
              (int)ipx_info.dense_cols);

  beersLogDev(log_options, BeersLogType::kInfo, "    Dependent rows    = %d\n",
              (int)ipx_info.dependent_rows);
  beersLogDev(log_options, BeersLogType::kInfo, "    Dependent cols    = %d\n",
              (int)ipx_info.dependent_cols);
  beersLogDev(log_options, BeersLogType::kInfo, "    Inconsistent rows = %d\n",
              (int)ipx_info.rows_inconsistent);
  beersLogDev(log_options, BeersLogType::kInfo, "    Inconsistent cols = %d\n",
              (int)ipx_info.cols_inconsistent);
  beersLogDev(log_options, BeersLogType::kInfo, "    Primal dropped    = %d\n",
              (int)ipx_info.primal_dropped);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Dual   dropped    = %d\n\n", (int)ipx_info.dual_dropped);

  beersLogDev(log_options, BeersLogType::kInfo,
              "    |Absolute primal residual| = %11.4g\n",
              ipx_info.abs_presidual);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    |Absolute   dual residual| = %11.4g\n",
              ipx_info.abs_dresidual);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    |Relative primal residual| = %11.4g\n",
              ipx_info.rel_presidual);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    |Relative   dual residual| = %11.4g\n\n",
              ipx_info.rel_dresidual);

  beersLogDev(log_options, BeersLogType::kInfo,
              "    Primal objective value     = %11.4g\n", ipx_info.pobjval);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Dual   objective value     = %11.4g\n", ipx_info.dobjval);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Relative objective gap     = %11.4g\n", ipx_info.rel_objgap);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Complementarity            = %11.4g\n\n",
              ipx_info.complementarity);

  beersLogDev(log_options, BeersLogType::kInfo, "    |x| = %11.4g\n",
              ipx_info.normx);
  beersLogDev(log_options, BeersLogType::kInfo, "    |y| = %11.4g\n",
              ipx_info.normy);
  beersLogDev(log_options, BeersLogType::kInfo, "    |z| = %11.4g\n\n",
              ipx_info.normz);

  beersLogDev(log_options, BeersLogType::kInfo,
              "    Objective value       = %11.4g\n", ipx_info.objval);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Primal infeasibility = %11.4g\n", ipx_info.primal_infeas);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Dual infeasibility   = %11.4g\n\n", ipx_info.dual_infeas);

  beersLogDev(log_options, BeersLogType::kInfo, "    IPM iter   = %d\n",
              (int)ipx_info.iter);
  beersLogDev(log_options, BeersLogType::kInfo, "    KKT iter 1 = %d\n",
              (int)ipx_info.kktiter1);
  beersLogDev(log_options, BeersLogType::kInfo, "    KKT iter 2 = %d\n",
              (int)ipx_info.kktiter2);
  beersLogDev(log_options, BeersLogType::kInfo, "    Basis repairs = %d\n",
              (int)ipx_info.basis_repairs);
  beersLogDev(log_options, BeersLogType::kInfo, "    Updates start     = %d\n",
              (int)ipx_info.updates_start);
  beersLogDev(log_options, BeersLogType::kInfo, "    Updates ipm       = %d\n",
              (int)ipx_info.updates_ipm);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Updates crossover = %d\n\n",
              (int)ipx_info.updates_crossover);

  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time total          = %8.2f\n\n", ipx_info.time_total);
  double sum_time = 0;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time IPM 1          = %8.2f\n", ipx_info.time_ipm1);
  sum_time += ipx_info.time_ipm1;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time IPM 2          = %8.2f\n", ipx_info.time_ipm2);
  sum_time += ipx_info.time_ipm2;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time starting basis = %8.2f\n",
              ipx_info.time_starting_basis);
  sum_time += ipx_info.time_starting_basis;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time crossover      = %8.2f\n", ipx_info.time_crossover);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Sum                 = %8.2f\n\n", sum_time);

  sum_time = 0;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time kkt_factorize  = %8.2f\n", ipx_info.time_kkt_factorize);
  sum_time += ipx_info.time_kkt_factorize;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time kkt_solve      = %8.2f\n", ipx_info.time_kkt_solve);
  sum_time += ipx_info.time_kkt_solve;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Sum                 = %8.2f\n\n", sum_time);

  sum_time = 0;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time maxvol         = %8.2f\n", ipx_info.time_maxvol);
  sum_time += ipx_info.time_maxvol;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time cr1            = %8.2f\n", ipx_info.time_cr1);
  sum_time += ipx_info.time_cr1;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time cr2            = %8.2f\n", ipx_info.time_cr2);
  sum_time += ipx_info.time_cr2;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Sum                 = %8.2f\n\n", sum_time);

  sum_time = 0;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time cr1_AAt        = %8.2f\n", ipx_info.time_cr1_AAt);
  sum_time += ipx_info.time_cr1_AAt;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time cr1_pre        = %8.2f\n", ipx_info.time_cr1_pre);
  sum_time += ipx_info.time_cr1_pre;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Sum  cr1            = %8.2f\n\n", sum_time);

  sum_time = 0;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time cr2_NNt        = %8.2f\n", ipx_info.time_cr2_NNt);
  sum_time += ipx_info.time_cr2_NNt;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time cr2_B          = %8.2f\n", ipx_info.time_cr2_B);
  sum_time += ipx_info.time_cr2_B;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time cr2_Bt         = %8.2f\n", ipx_info.time_cr2_Bt);
  sum_time += ipx_info.time_cr2_Bt;
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Sum  cr2            = %8.2f\n\n", sum_time);

  beersLogDev(log_options, BeersLogType::kInfo,
              "    Proportion of sparse FTRAN = %11.4g\n",
              ipx_info.ftran_sparse);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Proportion of sparse BTRAN = %11.4g\n\n",
              ipx_info.btran_sparse);

  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time FTRAN       = %8.2f\n", ipx_info.time_ftran);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time BTRAN       = %8.2f\n", ipx_info.time_btran);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time LU INVERT   = %8.2f\n", ipx_info.time_lu_invert);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time LU UPDATE   = %8.2f\n", ipx_info.time_lu_update);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Mean fill-in     = %11.4g\n", ipx_info.mean_fill);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Max fill-in      = %11.4g\n", ipx_info.max_fill);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Time symb INVERT = %11.4g\n\n", ipx_info.time_symb_invert);

  beersLogDev(log_options, BeersLogType::kInfo,
              "    Maxvol updates       = %d\n", (int)ipx_info.maxvol_updates);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Maxvol skipped       = %d\n", (int)ipx_info.maxvol_skipped);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Maxvol passes        = %d\n", (int)ipx_info.maxvol_passes);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Tableau num nonzeros = %d\n", (int)ipx_info.tbl_nnz);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Tbl max?             = %11.4g\n", ipx_info.tbl_max);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Frobnorm squared     = %11.4g\n", ipx_info.frobnorm_squared);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Lambda max           = %11.4g\n", ipx_info.lambdamax);
  beersLogDev(log_options, BeersLogType::kInfo,
              "    Volume increase      = %11.4g\n\n",
              ipx_info.volume_increase);
}

