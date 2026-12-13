/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersSolutionDebug.cpp
 * @brief
 */
#include "lp_data/BeersSolutionDebug.h"

#include <math.h>

#include <vector>

#include "lp_data/BeersDebug.h"
#include "lp_data/BeersModelUtils.h"
#include "util/BeersUtils.h"

const double large_relative_solution_param_error = 1e-12;
const double excessive_relative_solution_param_error =
    sqrt(large_relative_solution_param_error);

const double large_residual_error = 1e-12;
const double excessive_residual_error = sqrt(large_residual_error);

// Called from BeersSolve - solveLp
BeersDebugStatus debugBeersLpSolution(
    const std::string& message, const BeersLpSolverObject& solver_object) {
  // Non-trivially expensive analysis of a solution to a model
  //
  // Called to check the unscaled model status and solution params
  const bool check_model_status_and_beers_info = true;
  // Define an empty Hessian
  BeersHessian hessian;
  return debugBeersSolution(message, solver_object.options_, solver_object.lp_,
                            hessian, solver_object.solution_,
                            solver_object.basis_, solver_object.model_status_,
                            solver_object.beers_info_,
                            check_model_status_and_beers_info);
}

BeersDebugStatus debugBeersSolution(const string message,
                                    const BeersOptions& options,
                                    const BeersModel& model,
                                    const BeersSolution& solution,
                                    const BeersBasis& basis) {
  // Non-trivially expensive analysis of a solution to a model
  //
  // Called to report on KKT errors after solving a model when only
  // the solution (possibly only primal) and (possibly) basis are
  // known
  //
  // Set up a BeersModelStatus and BeersInfo just to
  // complete the parameter list.By setting
  // check_model_status_and_beers_info to be false they aren't
  // used.
  BeersModelStatus dummy_model_status;
  BeersInfo dummy_beers_info;
  // Call resetModelStatusAndSolutionParams to side-step compiler
  // warning.
  resetModelStatusAndBeersInfo(dummy_model_status, dummy_beers_info);
  const bool check_model_status_and_beers_info = false;
  return debugBeersSolution(
      message, options, model.lp_, model.hessian_, solution, basis,
      dummy_model_status, dummy_beers_info, check_model_status_and_beers_info);
}

BeersDebugStatus debugBeersSolution(
    const string message, const BeersOptions& options, const BeersModel& model,
    const BeersSolution& solution, const BeersBasis& basis,
    const BeersModelStatus model_status, const BeersInfo& info) {
  // Non-trivially expensive analysis of a solution to a model
  //
  // Called to check the HiGHS model_status and info
  //
  // Copy the data from info to beers_info so general method can be used
  //
  BeersInfo beers_info = info;
  const bool check_model_status_and_beers_info = true;
  return debugBeersSolution(message, options, model.lp_, model.hessian_,
                            solution, basis, model_status, beers_info,
                            check_model_status_and_beers_info);
}

BeersDebugStatus debugBeersSolution(
    const std::string& message, const BeersOptions& options, const BeersLp& lp,
    const BeersHessian& hessian, const BeersSolution& solution,
    const BeersBasis& basis, const BeersModelStatus model_status,
    const BeersInfo& beers_info, const bool check_model_status_and_beers_info) {
  // Non-trivially expensive analysis of a solution to a model
  //
  // Called to possibly check the model_status and beers_info,
  // and then report on the KKT and model status, plus any errors
  if (options.beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status;
  // Use local_model_status to for checking - or if it's not known
  BeersModelStatus local_model_status = BeersModelStatus::kNotset;
  // Use local_beers_info to determine beers_info for
  // checking - or if it's not known
  BeersInfo local_beers_info;
  if (check_model_status_and_beers_info) {
    double local_objective_function_value = 0;
    if (solution.value_valid)
      local_objective_function_value =
          lp.objectiveValue(solution.col_value) +
          hessian.objectiveValue(solution.col_value);
    local_beers_info.objective_function_value = local_objective_function_value;
  }
  BeersPrimalDualErrors primal_dual_errors;
  // Determine the extent to which KKT conditions are not satisfied,
  // accumulating data on primal/dual errors relating to any basis
  // implications and excessive residuals
  const bool get_residuals =
      true;  // options.beers_debug_level >= kBeersDebugLevelCostly;

  vector<double> gradient;
  const bool is_qp = hessian.dim_ > 0;
  if (is_qp) {
    hessian.product(solution.col_value, gradient);
  } else {
    gradient.assign(lp.num_col_, 0);
  }
  for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++)
    gradient[iCol] += lp.col_cost_[iCol];
  getKktFailures(options, is_qp, lp, gradient, solution, local_beers_info,
                 get_residuals);
  getPrimalDualBasisErrors(options, lp, solution, basis, primal_dual_errors);
  getPrimalDualGlpsolErrors(options, lp, gradient, solution,
                            primal_dual_errors);
  BeersInt& num_primal_infeasibility =
      local_beers_info.num_primal_infeasibilities;
  BeersInt& num_dual_infeasibility = local_beers_info.num_dual_infeasibilities;
  if (check_model_status_and_beers_info) {
    // Can assume that model_status and beers_info are known, so should be
    // checked
    local_model_status = model_status;
    // Check that beers_info is the same as when computed from scratch
    return_status =
        debugCompareBeersInfo(options, beers_info, local_beers_info);
    if (return_status != BeersDebugStatus::kOk) return return_status;
  } else {
    // Determine whether optimality can be reported
    if (num_primal_infeasibility == 0 && num_dual_infeasibility == 0)
      local_model_status = BeersModelStatus::kOptimal;
  }
  if (check_model_status_and_beers_info &&
      model_status == BeersModelStatus::kOptimal) {
    bool error_found = false;
    if (num_primal_infeasibility > 0) {
      error_found = true;
      beersLogDev(options.log_options, BeersLogType::kError,
                  "debugHighsLpSolution: %" BEERSINT_FORMAT
                  " primal infeasibilities but model status is %s\n",
                  num_primal_infeasibility,
                  utilModelStatusToString(model_status).c_str());
    }
    if (num_dual_infeasibility > 0) {
      error_found = true;
      beersLogDev(options.log_options, BeersLogType::kError,
                  "debugHighsLpSolution: %" BEERSINT_FORMAT
                  " dual infeasibilities but model status is %s\n",
                  num_dual_infeasibility,
                  utilModelStatusToString(model_status).c_str());
    }
    if (error_found) return BeersDebugStatus::kLogicalError;
  }
  // Report on the solution
  debugReportBeersSolution(message, options.log_options, local_beers_info,
                           local_model_status);
  // Analyse the primal and dual errors
  return_status = debugAnalysePrimalDualErrors(options, primal_dual_errors);
  return return_status;
}

void debugReportBeersSolution(const string message,
                              const BeersLogOptions& log_options,
                              const BeersInfo& beers_info,
                              const BeersModelStatus model_status) {
  beersLogDev(log_options, BeersLogType::kInfo, "\nHiGHS solution: %s\n",
              message.c_str());
  if (beers_info.num_primal_infeasibilities >= 0 ||
      beers_info.num_dual_infeasibilities >= 0) {
    beersLogDev(log_options, BeersLogType::kInfo, "Infeas:                ");
  }
  if (beers_info.num_primal_infeasibilities >= 0) {
    beersLogDev(log_options, BeersLogType::kInfo,
                "Pr %" BEERSINT_FORMAT "(Max %.4g, Sum %.4g); ",
                beers_info.num_primal_infeasibilities,
                beers_info.max_primal_infeasibility,
                beers_info.sum_primal_infeasibilities);
  }
  if (beers_info.num_dual_infeasibilities >= 0) {
    beersLogDev(log_options, BeersLogType::kInfo,
                "Du %" BEERSINT_FORMAT "(Max %.4g, Sum %.4g); ",
                beers_info.num_dual_infeasibilities,
                beers_info.max_dual_infeasibility,
                beers_info.sum_dual_infeasibilities);
  }
  beersLogDev(log_options, BeersLogType::kInfo, "Status: %s\n",
              utilModelStatusToString(model_status).c_str());
}

BeersDebugStatus debugBeersBasisConsistent(const BeersOptions& options,
                                           const BeersLp& lp,
                                           const BeersBasis& basis) {
  // Cheap analysis of a HiGHS basis, checking vector sizes, numbers
  // of basic/nonbasic variables
  if (options.beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  if (!basis.valid) return return_status;
  bool consistent = isBasisConsistent(lp, basis);
  if (!consistent) {
    beersLogUser(options.log_options, BeersLogType::kError,
                 "HiGHS basis inconsistency\n");
    assert(consistent);
    return_status = BeersDebugStatus::kLogicalError;
  }
  return return_status;
}

BeersDebugStatus debugBasisRightSize(const BeersOptions& options,
                                     const BeersLp& lp,
                                     const BeersBasis& basis) {
  if (options.beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  bool right_size = isBasisRightSize(lp, basis);
  if (!right_size) {
    beersLogUser(options.log_options, BeersLogType::kError,
                 "HiGHS basis size error\n");
    assert(right_size);
    return_status = BeersDebugStatus::kLogicalError;
  }
  return return_status;
}

BeersDebugStatus debugPrimalSolutionRightSize(const BeersOptions& options,
                                              const BeersLp& lp,
                                              const BeersSolution& solution) {
  if (options.beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  bool right_size = isPrimalSolutionRightSize(lp, solution);
  if (!right_size) {
    beersLogUser(options.log_options, BeersLogType::kError,
                 "HiGHS primal solution size error\n");
    assert(right_size);
    return_status = BeersDebugStatus::kLogicalError;
  }
  return return_status;
}

BeersDebugStatus debugDualSolutionRightSize(const BeersOptions& options,
                                            const BeersLp& lp,
                                            const BeersSolution& solution) {
  if (options.beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  bool right_size = isDualSolutionRightSize(lp, solution);
  if (!right_size) {
    beersLogUser(options.log_options, BeersLogType::kError,
                 "HiGHS dual solution size error\n");
    assert(right_size);
    return_status = BeersDebugStatus::kLogicalError;
  }
  return return_status;
}

// Methods below are not called externally

BeersDebugStatus debugAnalysePrimalDualErrors(
    const BeersOptions& options, BeersPrimalDualErrors& primal_dual_errors) {
  std::string value_adjective;
  BeersLogType report_level;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  const bool force_report = options.beers_debug_level >= kBeersDebugLevelCostly;
  if (primal_dual_errors.num_nonzero_basic_duals >= 0) {
    if (primal_dual_errors.num_nonzero_basic_duals > 0) {
      value_adjective = "Error";
      report_level = BeersLogType::kError;
      return_status = BeersDebugStatus::kLogicalError;
    } else {
      value_adjective = "";
      report_level = BeersLogType::kVerbose;
      return_status = BeersDebugStatus::kOk;
    }
    if (force_report) report_level = BeersLogType::kInfo;
    beersLogDev(
        options.log_options, report_level,
        "PrDuErrors : %-9s Nonzero basic duals:       num = %7" BEERSINT_FORMAT
        "; "
        "max = %9.4g; sum = %9.4g\n",
        value_adjective.c_str(), primal_dual_errors.num_nonzero_basic_duals,
        primal_dual_errors.max_nonzero_basic_dual,
        primal_dual_errors.sum_nonzero_basic_duals);
  }
  if (primal_dual_errors.num_off_bound_nonbasic >= 0) {
    if (primal_dual_errors.num_off_bound_nonbasic > 0) {
      value_adjective = "Error";
      report_level = BeersLogType::kError;
      return_status = BeersDebugStatus::kLogicalError;
    } else {
      value_adjective = "";
      report_level = BeersLogType::kVerbose;
      return_status = BeersDebugStatus::kOk;
    }
    if (force_report) report_level = BeersLogType::kInfo;
    beersLogDev(
        options.log_options, report_level,
        "PrDuErrors : %-9s Off-bound nonbasic values: num = %7" BEERSINT_FORMAT
        "; "
        "max = %9.4g; sum = %9.4g\n",
        value_adjective.c_str(), primal_dual_errors.num_off_bound_nonbasic,
        primal_dual_errors.max_off_bound_nonbasic,
        primal_dual_errors.sum_off_bound_nonbasic);
  }
  if (primal_dual_errors.glpsol_num_primal_residual_errors >= 0) {
    if (primal_dual_errors.glpsol_max_primal_residual.absolute_value >
        excessive_residual_error) {
      value_adjective = "Excessive";
      report_level = BeersLogType::kError;
      return_status = BeersDebugStatus::kError;
    } else if (primal_dual_errors.glpsol_max_primal_residual.absolute_value >
               large_residual_error) {
      value_adjective = "Large";
      report_level = BeersLogType::kDetailed;
      return_status = BeersDebugStatus::kWarning;
    } else {
      value_adjective = "";
      report_level = BeersLogType::kVerbose;
      return_status = BeersDebugStatus::kOk;
    }
    if (force_report) report_level = BeersLogType::kInfo;
    beersLogDev(
        options.log_options, report_level,
        "PrDuErrors : %-9s Primal residual:           num = %7" BEERSINT_FORMAT
        "; "
        "max = %9.4g\n",
        value_adjective.c_str(),
        primal_dual_errors.glpsol_num_primal_residual_errors,
        primal_dual_errors.glpsol_max_primal_residual.absolute_value);
  }
  if (primal_dual_errors.glpsol_num_dual_residual_errors >= 0) {
    if (primal_dual_errors.glpsol_max_dual_residual.absolute_value >
        excessive_residual_error) {
      value_adjective = "Excessive";
      report_level = BeersLogType::kError;
      return_status = BeersDebugStatus::kError;
    } else if (primal_dual_errors.glpsol_max_dual_residual.absolute_value >
               large_residual_error) {
      value_adjective = "Large";
      report_level = BeersLogType::kDetailed;
      return_status = BeersDebugStatus::kWarning;
    } else {
      value_adjective = "";
      report_level = BeersLogType::kVerbose;
      return_status = BeersDebugStatus::kOk;
    }
    if (force_report) report_level = BeersLogType::kInfo;
    beersLogDev(
        options.log_options, report_level,
        "PrDuErrors : %-9s Dual residual:             num = %7" BEERSINT_FORMAT
        "; "
        "max = %9.4g\n",
        value_adjective.c_str(),
        primal_dual_errors.glpsol_num_dual_residual_errors,
        primal_dual_errors.glpsol_max_dual_residual.absolute_value);
  }
  return return_status;
}

BeersDebugStatus debugCompareBeersInfo(const BeersOptions& options,
                                       const BeersInfo& beers_info0,
                                       const BeersInfo& beers_info1) {
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  return_status = debugWorseStatus(
      debugCompareBeersInfoObjective(options, beers_info0, beers_info1),
      return_status);
  return_status = debugWorseStatus(
      debugCompareBeersInfoStatus(options, beers_info0, beers_info1),
      return_status);
  return_status = debugWorseStatus(
      debugCompareBeersInfoInfeasibility(options, beers_info0, beers_info1),
      return_status);
  return return_status;
}

BeersDebugStatus debugCompareBeersInfoObjective(const BeersOptions& options,
                                                const BeersInfo& beers_info0,
                                                const BeersInfo& beers_info1) {
  return debugCompareBeersInfoDouble("objective_function_value", options,
                                     beers_info0.objective_function_value,
                                     beers_info1.objective_function_value);
}

BeersDebugStatus debugCompareBeersInfoStatus(const BeersOptions& options,
                                             const BeersInfo& beers_info0,
                                             const BeersInfo& beers_info1) {
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  return_status = debugWorseStatus(
      debugCompareBeersInfoInteger("primal_status", options,
                                   beers_info0.primal_solution_status,
                                   beers_info1.primal_solution_status),
      return_status);
  return_status = debugWorseStatus(
      debugCompareBeersInfoInteger("dual_status", options,
                                   beers_info0.dual_solution_status,
                                   beers_info1.dual_solution_status),
      return_status);
  return return_status;
}

BeersDebugStatus debugCompareBeersInfoInfeasibility(
    const BeersOptions& options, const BeersInfo& beers_info0,
    const BeersInfo& beers_info1) {
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  return_status = debugWorseStatus(
      debugCompareBeersInfoInteger("num_primal_infeasibility", options,
                                   beers_info0.num_primal_infeasibilities,
                                   beers_info1.num_primal_infeasibilities),
      return_status);
  return_status = debugWorseStatus(
      debugCompareBeersInfoDouble("sum_primal_infeasibility", options,
                                  beers_info0.sum_primal_infeasibilities,
                                  beers_info1.sum_primal_infeasibilities),
      return_status);
  return_status = debugWorseStatus(
      debugCompareBeersInfoDouble("max_primal_infeasibility", options,
                                  beers_info0.max_primal_infeasibility,
                                  beers_info1.max_primal_infeasibility),
      return_status);

  return_status = debugWorseStatus(
      debugCompareBeersInfoInteger("num_dual_infeasibility", options,
                                   beers_info0.num_dual_infeasibilities,
                                   beers_info1.num_dual_infeasibilities),
      return_status);
  return_status = debugWorseStatus(
      debugCompareBeersInfoDouble("sum_dual_infeasibility", options,
                                  beers_info0.sum_dual_infeasibilities,
                                  beers_info1.sum_dual_infeasibilities),
      return_status);
  return_status = debugWorseStatus(
      debugCompareBeersInfoDouble("max_dual_infeasibility", options,
                                  beers_info0.max_dual_infeasibility,
                                  beers_info1.max_dual_infeasibility),
      return_status);
  return return_status;
}

BeersDebugStatus debugCompareBeersInfoDouble(const string name,
                                             const BeersOptions& options,
                                             const double v0, const double v1) {
  if (v0 == v1) return BeersDebugStatus::kOk;
  double delta = beersRelativeDifference(v0, v1);
  std::string value_adjective;
  BeersLogType report_level;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  if (delta > excessive_relative_solution_param_error) {
    value_adjective = "Excessive";
    report_level = BeersLogType::kError;
    return_status = BeersDebugStatus::kError;
  } else if (delta > large_relative_solution_param_error) {
    value_adjective = "Large";
    report_level = BeersLogType::kDetailed;
    return_status = BeersDebugStatus::kWarning;
  } else {
    value_adjective = "OK";
    report_level = BeersLogType::kVerbose;
  }
  beersLogDev(options.log_options, report_level,
              "SolutionPar:  %-9s relative difference of %9.4g for %s\n",
              value_adjective.c_str(), delta, name.c_str());
  return return_status;
}

BeersDebugStatus debugCompareBeersInfoInteger(const string name,
                                              const BeersOptions& options,
                                              const BeersInt v0,
                                              const BeersInt v1) {
  if (v0 == v1) return BeersDebugStatus::kOk;
  beersLogDev(options.log_options, BeersLogType::kError,
              "SolutionPar:  difference of %" BEERSINT_FORMAT " for %s\n",
              v1 - v0, name.c_str());
  return BeersDebugStatus::kLogicalError;
}
