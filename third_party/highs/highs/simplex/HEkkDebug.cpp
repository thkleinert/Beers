/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HEkkDebug.cpp
 * @brief
 */

#include <cassert>
#include <cmath>
#include <string>

#include "lp_data/BeersDebug.h"
#include "lp_data/BeersModelUtils.h"
#include "simplex/HEkk.h"
#include "simplex/HSimplexReport.h"

using std::abs;
using std::max;

const double ok_feasibility_difference = 1e-3;

const double large_basic_dual = 1e-12;
const double excessive_basic_dual = sqrt(large_basic_dual);

const double large_residual_error = 1e-12;
const double excessive_residual_error = sqrt(large_residual_error);

const double updated_dual_small_relative_error = 1e-12;
const double updated_dual_large_relative_error =
    sqrt(updated_dual_small_relative_error);
const double updated_dual_small_absolute_error = 1e-6;
const double updated_dual_large_absolute_error =
    sqrt(updated_dual_small_absolute_error);

void HEkk::debugInitialise() {
  debug_solve_call_num_++;
  debug_initial_build_synthetic_tick_ = build_synthetic_tick_;
}

BeersDebugStatus HEkk::debugSimplex(const std::string message,
                                    const SimplexAlgorithm algorithm,
                                    const BeersInt phase,
                                    const bool initialise) const {
  if (this->options_->beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  static double max_max_basic_dual;
  static double max_max_primal_residual;
  static double max_max_dual_residual;
  if (initialise) {
    max_max_basic_dual = 0;
    max_max_primal_residual = 0;
    max_max_dual_residual = 0;
    return ::BeersDebugStatus::kOk;
  }
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  const BeersLp& lp = this->lp_;
  const BeersSimplexInfo& info = this->info_;
  const SimplexBasis& basis = this->basis_;
  const BeersOptions& options = *(this->options_);

  const BeersInt num_col = lp.num_col_;
  const BeersInt num_row = lp.num_row_;
  const BeersInt num_tot = num_col + num_row;
  const BeersInt iteration_count = this->iteration_count_;
  std::string value_adjective;
  BeersLogType report_level;

  // Check the nonbasic flags are all kNonbasicFlagTrue or kNonbasicFlagFalse
  for (BeersInt iVar = 0; iVar < num_tot; iVar++) {
    BeersInt flag = basis.nonbasicFlag_[iVar];
    bool flag_error = flag != kNonbasicFlagTrue && flag != kNonbasicFlagFalse;
    if (flag_error) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Variable %" BEERSINT_FORMAT
                  " has "
                  "nonbasic flag = %" BEERSINT_FORMAT "\n",
                  message.c_str(), iteration_count, iVar, flag);
      assert(!flag_error);
      return BeersDebugStatus::kLogicalError;
    }
  }
  const double primal_feasibility_tolerance =
      options.primal_feasibility_tolerance;
  const double dual_feasibility_tolerance = options.dual_feasibility_tolerance;
  BeersInt num_dual_infeasibility = 0;
  double max_dual_infeasibility = 0;
  double sum_dual_infeasibility = 0;
  BeersInt num_primal_infeasibility = 0;
  double max_primal_infeasibility = 0;
  double sum_primal_infeasibility = 0;
  // Check the nonbasic variables
  for (BeersInt iVar = 0; iVar < num_tot; iVar++) {
    if (basis.nonbasicFlag_[iVar] == kNonbasicFlagFalse) continue;
    // For nonbasic variables, check that they are on a bound (or free
    // at 0 with correct nonbasic move. Determine dual infeasibilities
    double dual = info.workDual_[iVar];
    double lower = info.workLower_[iVar];
    double upper = info.workUpper_[iVar];
    double value = info.workValue_[iVar];
    double primal_error = 0;
    double dual_infeasibility = 0;
    BeersInt move;
    if (lower == upper) {
      primal_error = abs(lower - value);
      move = kNonbasicMoveZe;
    } else if (value == lower) {
      move = kNonbasicMoveUp;
      dual_infeasibility = max(-dual, 0.);
    } else if (value == upper) {
      move = kNonbasicMoveDn;
      dual_infeasibility = max(dual, 0.);
    } else {
      // If not fixed or at a bound, only valid status can be zero and free
      primal_error = abs(value);
      move = kNonbasicMoveZe;
      dual_infeasibility = abs(dual);
    }
    if (dual_infeasibility > 0) {
      if (dual_infeasibility > dual_feasibility_tolerance) {
        num_dual_infeasibility++;
      }
      max_dual_infeasibility = max(dual_infeasibility, max_dual_infeasibility);
      sum_dual_infeasibility += dual_infeasibility;
    }
    if (primal_error) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Nonbasic variable %" BEERSINT_FORMAT
                  " "
                  "has primal error "
                  "= %g for [%g, %g, %g]\n",
                  message.c_str(), iteration_count, iVar, primal_error, lower,
                  value, upper);
      assert(!primal_error);
      return BeersDebugStatus::kLogicalError;
    }
    bool move_error = move != basis.nonbasicMove_[iVar];
    if (move_error) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Nonbasic variable %" BEERSINT_FORMAT
                  " "
                  "has move error "
                  "[%" BEERSINT_FORMAT " <> %" BEERSINT_FORMAT
                  "] for [%g, %g, %g]\n",
                  message.c_str(), iteration_count, iVar, move,
                  basis.nonbasicMove_[iVar], lower, value, upper);
      assert(!move_error);
      return BeersDebugStatus::kLogicalError;
    }
  }
  // Check the basic variables
  double max_basic_dual = 0;
  const double base =
      info.primal_simplex_phase1_cost_perturbation_multiplier * 5e-7;
  for (BeersInt iRow = 0; iRow < num_row; iRow++) {
    BeersInt iVar = basis.basicIndex_[iRow];
    // For basic variables, check that the nonbasic flag isn't set,
    // that nonbasicMove is zero, that baseLower/Upper are correct,
    // that the dual is zero and, in primal phase 1, that the cost is
    // correct. Determine primal infeasibilities
    bool nonbasicFlag_error = basis.nonbasicFlag_[iVar] == kNonbasicFlagTrue;
    if (nonbasicFlag_error) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Basic variable %" BEERSINT_FORMAT
                  " "
                  "has nonbasicFlag = %" BEERSINT_FORMAT "\n",
                  message.c_str(), iteration_count, iVar,
                  basis.nonbasicFlag_[iVar]);
      assert(!nonbasicFlag_error);
      return BeersDebugStatus::kLogicalError;
    }
    bool nonbasicMove_error = (basis.nonbasicMove_[iVar] != 0);
    if (nonbasicMove_error) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Basic variable %" BEERSINT_FORMAT
                  " "
                  "has nonbasicMove = %" BEERSINT_FORMAT "\n",
                  message.c_str(), iteration_count, iVar,
                  basis.nonbasicMove_[iVar]);
      assert(!nonbasicMove_error);
      return BeersDebugStatus::kLogicalError;
    }
    double workLower = info.workLower_[iVar];
    double workUpper = info.workUpper_[iVar];
    double cost = info.workCost_[iVar];
    double dual = info.workDual_[iVar];
    double lower = info.baseLower_[iRow];
    double upper = info.baseUpper_[iRow];
    double value = info.baseValue_[iRow];
    bool baseBound_error = workLower != lower || workUpper != upper;
    if (baseBound_error) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Basic variable %" BEERSINT_FORMAT
                  " "
                  "(in row %" BEERSINT_FORMAT
                  ") has "
                  "baseBound [%g, %g] and workBound [%g, %g]\n",
                  message.c_str(), iteration_count, iVar, iRow, lower, upper,
                  workLower, workUpper);
      assert(!baseBound_error);
      return BeersDebugStatus::kLogicalError;
    }
    max_basic_dual = max(abs(dual), max_basic_dual);
    BeersInt bound_violated = 0;
    if (value < lower - primal_feasibility_tolerance) {
      bound_violated = -1;
    } else if (value > upper + primal_feasibility_tolerance) {
      bound_violated = 1;
    }
    if (algorithm == SimplexAlgorithm::kPrimal && phase == 1) {
      double primal_phase1_cost = bound_violated;
      if (base) primal_phase1_cost *= 1 + base * info.numTotRandomValue_[iRow];
      bool primal_phase1_cost_error = (abs(cost - primal_phase1_cost) != 0.0);
      if (primal_phase1_cost_error) {
        beersLogDev(options.log_options, BeersLogType::kError,
                    "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                    " Basic variable %" BEERSINT_FORMAT
                    " "
                    "(in row %" BEERSINT_FORMAT
                    ") has "
                    "primal phase 1 cost %g for [%g, %g, %g]\n",
                    message.c_str(), iteration_count, iVar, iRow, cost, lower,
                    value, upper);
        assert(!primal_phase1_cost_error);
        return BeersDebugStatus::kLogicalError;
      }
    }
    if (!bound_violated) continue;
    // @primal_infeasibility calculation
    double primal_infeasibility = 0;
    if (bound_violated < 0) {
      primal_infeasibility = lower - value;
    } else {
      primal_infeasibility = value - upper;
    }
    if (primal_infeasibility > primal_feasibility_tolerance)
      num_primal_infeasibility++;
    max_primal_infeasibility =
        max(primal_infeasibility, max_primal_infeasibility);
    sum_primal_infeasibility += primal_infeasibility;
  }
  // Report on basic dual values
  if (max_basic_dual > excessive_basic_dual) {
    value_adjective = "Excessive";
    report_level = BeersLogType::kInfo;
    return_status = debugWorseStatus(BeersDebugStatus::kError, return_status);
  } else if (max_basic_dual > large_basic_dual) {
    value_adjective = "Large";
    report_level = BeersLogType::kDetailed;
    return_status = debugWorseStatus(BeersDebugStatus::kWarning, return_status);
  } else {
    value_adjective = "OK";
    report_level = BeersLogType::kVerbose;
    return_status = debugWorseStatus(BeersDebugStatus::kOk, return_status);
  }
  if (max_basic_dual > 2 * max_max_basic_dual) {
    beersLogDev(options.log_options, report_level,
                "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                " %-9s max   basic dual = %9.4g\n",
                message.c_str(), iteration_count, value_adjective.c_str(),
                max_basic_dual);
    max_max_basic_dual = max_basic_dual;
  }
  // Check that the number, max and sums of primal and dual infeasibilities (if
  // known) are correct
  const BeersInt info_num_primal_infeasibility =
      this->info_.num_primal_infeasibilities;
  if (info_num_primal_infeasibility >= 0) {
    const bool illegal_num_primal_infeasibility =
        num_primal_infeasibility != info_num_primal_infeasibility;
    if (illegal_num_primal_infeasibility) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Should have %" BEERSINT_FORMAT
                  " not "
                  "%" BEERSINT_FORMAT " primal infeasibilities\n",
                  message.c_str(), iteration_count, num_primal_infeasibility,
                  info_num_primal_infeasibility);
      assert(!illegal_num_primal_infeasibility);
      return BeersDebugStatus::kLogicalError;
    }
  }
  const double info_max_primal_infeasibility =
      this->info_.max_primal_infeasibility;
  if (info_max_primal_infeasibility != kBeersIllegalInfeasibilityMeasure) {
    const bool illegal_max_primal_infeasibility =
        abs(max_primal_infeasibility - info_max_primal_infeasibility) >
        ok_feasibility_difference;
    if (illegal_max_primal_infeasibility) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Should have %g not "
                  "%g max primal infeasibility\n",
                  message.c_str(), iteration_count, max_primal_infeasibility,
                  info_max_primal_infeasibility);
      assert(!illegal_max_primal_infeasibility);
      return BeersDebugStatus::kLogicalError;
    }
  }
  const double info_sum_primal_infeasibility =
      this->info_.sum_primal_infeasibilities;
  if (info_sum_primal_infeasibility != kBeersIllegalInfeasibilityMeasure) {
    const bool illegal_sum_primal_infeasibility =
        abs(sum_primal_infeasibility - info_sum_primal_infeasibility) >
        ok_feasibility_difference;
    if (illegal_sum_primal_infeasibility) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Should have %g not "
                  "%g sum primal infeasibilities\n",
                  message.c_str(), iteration_count, sum_primal_infeasibility,
                  info_sum_primal_infeasibility);
      assert(!illegal_sum_primal_infeasibility);
      return BeersDebugStatus::kLogicalError;
    }
  }
  const BeersInt info_num_dual_infeasibility =
      this->info_.num_dual_infeasibilities;
  if (info_num_dual_infeasibility >= 0) {
    const bool illegal_num_dual_infeasibility =
        num_dual_infeasibility != info_num_dual_infeasibility;
    if (illegal_num_dual_infeasibility) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Should have %" BEERSINT_FORMAT
                  " not "
                  "%" BEERSINT_FORMAT " dual infeasibilities\n",
                  message.c_str(), iteration_count, num_dual_infeasibility,
                  info_num_dual_infeasibility);
      assert(!illegal_num_dual_infeasibility);
      return BeersDebugStatus::kLogicalError;
    }
  }
  const double info_max_dual_infeasibility = this->info_.max_dual_infeasibility;
  if (info_max_dual_infeasibility != kBeersIllegalInfeasibilityMeasure) {
    const bool illegal_max_dual_infeasibility =
        abs(max_dual_infeasibility - info_max_dual_infeasibility) >
        ok_feasibility_difference;
    if (illegal_max_dual_infeasibility) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Should have %g not "
                  "%g max dual infeasibility\n",
                  message.c_str(), iteration_count, max_dual_infeasibility,
                  info_max_dual_infeasibility);
      assert(!illegal_max_dual_infeasibility);
      return BeersDebugStatus::kLogicalError;
    }
  }
  const double info_sum_dual_infeasibility =
      this->info_.sum_dual_infeasibilities;
  if (info_sum_dual_infeasibility != kBeersIllegalInfeasibilityMeasure) {
    const bool illegal_sum_dual_infeasibility =
        abs(sum_dual_infeasibility - info_sum_dual_infeasibility) >
        ok_feasibility_difference;
    if (illegal_sum_dual_infeasibility) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                  " Should have %g not "
                  "%g sum dual infeasibilities\n",
                  message.c_str(), iteration_count, sum_dual_infeasibility,
                  info_sum_dual_infeasibility);
      assert(!illegal_sum_dual_infeasibility);
      return BeersDebugStatus::kLogicalError;
    }
  }
  // Check any assumed feasibility
  bool require_primal_feasible_in_primal_simplex =
      algorithm == SimplexAlgorithm::kPrimal && (phase == 0 || phase == 2);
  bool require_primal_feasible_in_dual_simplex =
      algorithm == SimplexAlgorithm::kDual && phase == 0;
  bool require_primal_feasible = require_primal_feasible_in_primal_simplex ||
                                 require_primal_feasible_in_dual_simplex;
  bool illegal_primal_infeasibility =
      require_primal_feasible && num_primal_infeasibility > 0;
  if (illegal_primal_infeasibility) {
    // Should be primal feasible, but isn't
    beersLogDev(options.log_options, BeersLogType::kError,
                "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                " Should be primal "
                "feasible, but num / max "
                "/ sum primal infeasibility is %" BEERSINT_FORMAT
                " / %g / %g\n",
                message.c_str(), iteration_count, num_primal_infeasibility,
                max_primal_infeasibility, sum_primal_infeasibility);
    assert(!illegal_primal_infeasibility);
    return BeersDebugStatus::kLogicalError;
  }
  bool require_dual_feasible_in_dual_simplex =
      algorithm == SimplexAlgorithm::kDual && this->status_.has_fresh_rebuild &&
      this->info_.allow_cost_perturbation;

  bool illegal_dual_infeasibility =
      (require_dual_feasible_in_dual_simplex || phase == 0) &&
      num_dual_infeasibility > 0;
  if (illegal_dual_infeasibility) {
    // Dual simplex or optimal but has dual infeasibilities
    beersLogDev(options.log_options, BeersLogType::kError,
                "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                " Should be dual "
                "feasible, but num / max / "
                "sum dual infeasibility is %" BEERSINT_FORMAT
                " / %g / %g; Phase = %" BEERSINT_FORMAT "; status = %s\n",
                message.c_str(), iteration_count, num_dual_infeasibility,
                max_dual_infeasibility, sum_dual_infeasibility, phase,
                utilModelStatusToString(this->model_status_).c_str());
    assert(!illegal_dual_infeasibility);
    return BeersDebugStatus::kLogicalError;
  }

  if (this->options_->beers_debug_level < kBeersDebugLevelCostly)
    return return_status;
  // Now determine the primal and dual residuals.
  //
  // This uses the primal values for the columns to determine row
  // activities that are checked against the primal values for the
  // rows. It uses the pi vector to determine column duals. The
  // entries of the pi vector are the negated duals for nonbasic rows,
  // and costs for basic rows. The latter are normally zero, but will
  // be nonzero if the constraint is violated in primal phase 1, or if
  // the row cost is a perturbed zero in dual simplex.
  vector<double> primal_value(num_tot);
  vector<double> dual_value(num_tot);
  for (BeersInt iVar = 0; iVar < num_tot; iVar++) {
    primal_value[iVar] = info.workValue_[iVar];
    dual_value[iVar] = info.workDual_[iVar];
  }
  for (BeersInt iRow = 0; iRow < num_row; iRow++) {
    BeersInt iVar = basis.basicIndex_[iRow];
    primal_value[iVar] = info.baseValue_[iRow];
    dual_value[iVar] = -info.workCost_[iVar];
  }
  // Accumulate primal_activities
  double max_dual_residual = 0;
  vector<double> primal_activity(num_row, 0);
  for (BeersInt iCol = 0; iCol < num_col; iCol++) {
    double dual = info.workCost_[iCol];
    double value = primal_value[iCol];
    for (BeersInt iEl = lp.a_matrix_.start_[iCol];
         iEl < lp.a_matrix_.start_[iCol + 1]; iEl++) {
      BeersInt iRow = lp.a_matrix_.index_[iEl];
      BeersInt iVar = num_col + iRow;
      double Avalue = lp.a_matrix_.value_[iEl];
      primal_activity[iRow] += value * Avalue;
      dual += dual_value[iVar] * Avalue;
    }
    double dual_residual = abs(dual - info.workDual_[iCol]);
    max_dual_residual = max(dual_residual, max_dual_residual);
  }
  // Remember that simplex row values are the negated row activities
  double max_primal_residual = 0;
  for (BeersInt iRow = 0; iRow < num_row; iRow++) {
    BeersInt iVar = num_col + iRow;
    double primal_residual = abs(primal_activity[iRow] + primal_value[iVar]);
    max_primal_residual = max(primal_residual, max_primal_residual);
  }
  if (max_primal_residual > excessive_residual_error) {
    value_adjective = "Excessive";
    report_level = BeersLogType::kInfo;
    return_status = debugWorseStatus(BeersDebugStatus::kError, return_status);
  } else if (max_primal_residual > large_residual_error) {
    value_adjective = "Large";
    report_level = BeersLogType::kDetailed;
    return_status = debugWorseStatus(BeersDebugStatus::kWarning, return_status);
  } else {
    value_adjective = "OK";
    report_level = BeersLogType::kVerbose;
    return_status = debugWorseStatus(BeersDebugStatus::kOk, return_status);
  }
  if (max_primal_residual > 2 * max_max_primal_residual) {
    beersLogDev(options.log_options, report_level,
                "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                " %-9s max primal residual = %9.4g\n",
                message.c_str(), iteration_count, value_adjective.c_str(),
                max_primal_residual);
    max_max_primal_residual = max_primal_residual;
  }
  if (max_dual_residual > excessive_residual_error) {
    value_adjective = "Excessive";
    report_level = BeersLogType::kInfo;
    return_status = debugWorseStatus(BeersDebugStatus::kError, return_status);
  } else if (max_dual_residual > large_residual_error) {
    value_adjective = "Large";
    report_level = BeersLogType::kDetailed;
    return_status = debugWorseStatus(BeersDebugStatus::kWarning, return_status);
  } else {
    value_adjective = "OK";
    report_level = BeersLogType::kVerbose;
    return_status = debugWorseStatus(BeersDebugStatus::kOk, return_status);
  }
  if (max_dual_residual > 2 * max_max_dual_residual) {
    beersLogDev(options.log_options, report_level,
                "HEkk::debugSimplex - %s: Iteration %" BEERSINT_FORMAT
                " %-9s max   dual residual = %9.4g\n",
                message.c_str(), iteration_count, value_adjective.c_str(),
                max_dual_residual);
    max_max_dual_residual = max_dual_residual;
  }
  return return_status;
}

// Methods below are not called externally

void HEkk::debugReportReinvertOnNumericalTrouble(
    const std::string method_name, const double numerical_trouble_measure,
    const double alpha_from_col, const double alpha_from_row,
    const double numerical_trouble_tolerance, const bool reinvert) const {
  if (this->options_->beers_debug_level < kBeersDebugLevelCheap) return;
  const double abs_alpha_from_col = abs(alpha_from_col);
  const double abs_alpha_from_row = abs(alpha_from_row);
  const double abs_alpha_diff = abs(abs_alpha_from_col - abs_alpha_from_row);
  const BeersInt iteration_count = this->iteration_count_;
  const BeersInt update_count = this->info_.update_count;
  const std::string model_name = this->lp_.model_name_;

  const bool numerical_trouble =
      numerical_trouble_measure > numerical_trouble_tolerance;
  const bool near_numerical_trouble =
      10 * numerical_trouble_measure > numerical_trouble_tolerance;

  const bool wrong_sign = alpha_from_col * alpha_from_row <= 0;
  if (!near_numerical_trouble && !wrong_sign) return;
  std::string adjective;
  if (numerical_trouble) {
    adjective = "       exceeds";
  } else if (near_numerical_trouble) {
    adjective = "almost exceeds";
  } else {
    adjective = "clearly satisfies";
  }
  beersLogDev(this->options_->log_options, BeersLogType::kWarning,
              "%s (%s) [Iter %" BEERSINT_FORMAT "; Update %" BEERSINT_FORMAT
              "] Col: %11.4g; Row: %11.4g; Diff "
              "= %11.4g: Measure %11.4g %s %11.4g\n",
              method_name.c_str(), model_name.c_str(), iteration_count,
              update_count, abs_alpha_from_col, abs_alpha_from_row,
              abs_alpha_diff, numerical_trouble_measure, adjective.c_str(),
              numerical_trouble_tolerance);
  if (wrong_sign) {
    beersLogDev(this->options_->log_options, BeersLogType::kWarning,
                "   Incompatible signs for Col: %11.4g and Row: %11.4g\n",
                alpha_from_col, alpha_from_row);
  }
  if ((numerical_trouble || wrong_sign) && !reinvert) {
    beersLogDev(this->options_->log_options, BeersLogType::kWarning,
                "   Numerical trouble or wrong sign and not reinverting\n");
  }
}

BeersDebugStatus HEkk::debugUpdatedDual(const double updated_dual,
                                        const double computed_dual) const {
  const BeersOptions& options = *(this->options_);
  if (options.beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  std::string error_adjective;
  BeersLogType report_level;
  double updated_dual_absolute_error = abs(updated_dual - computed_dual);
  double updated_dual_relative_error =
      updated_dual_absolute_error / max(abs(computed_dual), 1.0);
  bool sign_error = updated_dual * computed_dual <= 0;
  bool at_least_small_error =
      sign_error ||
      updated_dual_absolute_error > updated_dual_small_absolute_error ||
      updated_dual_relative_error > updated_dual_small_relative_error;
  if (!at_least_small_error) return return_status;

  if (updated_dual_relative_error > updated_dual_large_relative_error ||
      updated_dual_absolute_error > updated_dual_large_absolute_error) {
    error_adjective = "Large";
    report_level = BeersLogType::kInfo;
    return_status = BeersDebugStatus::kLargeError;
  } else if (updated_dual_relative_error > updated_dual_small_relative_error ||
             updated_dual_absolute_error > updated_dual_small_absolute_error) {
    error_adjective = "Small";
    report_level = BeersLogType::kDetailed;
    return_status = BeersDebugStatus::kSmallError;
  } else {
    error_adjective = "OK";
    report_level = BeersLogType::kVerbose;
    return_status = BeersDebugStatus::kOk;
  }
  if (sign_error) {
    report_level = BeersLogType::kInfo;
    return_status = BeersDebugStatus::kLargeError;
  }
  beersLogDev(
      options.log_options, report_level,
      "UpdatedDual:  %-9s absolute (%9.4g) or relative (%9.4g) error in "
      "updated dual value",
      error_adjective.c_str(), updated_dual_absolute_error,
      updated_dual_relative_error);
  if (sign_error) {
    beersLogDev(options.log_options, report_level,
                ": Also sign error with (%9.4g, %9.4g)\n", updated_dual,
                computed_dual);
  } else {
    beersLogDev(options.log_options, report_level, "\n");
  }
  return return_status;
}

BeersDebugStatus HEkk::debugRetainedDataOk(const BeersLp& lp) const {
  if (!this->status_.initialised_for_new_lp ||
      this->options_->beers_debug_level < kBeersDebugLevelCostly)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;

  const BeersOptions& options = *(this->options_);
  if (this->status_.has_basis) {
    BeersDebugStatus call_status = this->debugBasisCorrect(&lp);
    const bool basis_correct =
        debugDebugToBeersStatus(call_status) != BeersStatus::kError;
    if (!basis_correct) {
      beersLogDev(options.log_options, BeersLogType::kError,
                  "Supposed to be a Simplex basis, but incorrect\n");
      assert(basis_correct);
      return_status = BeersDebugStatus::kLogicalError;
    }
  }

  if (this->status_.has_invert) {
    BeersDebugStatus call_status =
        this->debugNlaCheckInvert("HEkk::debugRetainedDataOk");
    const bool invert_ok =
        debugDebugToBeersStatus(call_status) != BeersStatus::kError;
    if (!invert_ok) {
      beersLogDev(
          options.log_options, BeersLogType::kError,
          "Supposed to be a simplex basis inverse, but too inaccurate\n");
      assert(invert_ok);
      return_status = BeersDebugStatus::kLogicalError;
    }
  }
  return return_status;
}

BeersDebugStatus HEkk::debugBasisCorrect(const BeersLp* lp) const {
  // Nontrivially expensive analysis of a Simplex basis, checking
  // consistency, and then correctness of nonbasicMove
  const BeersOptions& options = *(this->options_);
  if (options.beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  const bool consistent =
      this->debugBasisConsistent() != BeersDebugStatus::kLogicalError;
  if (!consistent) {
    beersLogDev(options.log_options, BeersLogType::kError,
                "Supposed to be a Simplex basis, but not consistent\n");
    assert(consistent);
    return_status = BeersDebugStatus::kLogicalError;
  }
  if (options.beers_debug_level < kBeersDebugLevelCostly) return return_status;
  const bool correct_nonbasicMove =
      this->debugNonbasicMove(lp) != BeersDebugStatus::kLogicalError;
  if (!correct_nonbasicMove) {
    beersLogDev(
        options.log_options, BeersLogType::kError,
        "Supposed to be a Simplex basis, but nonbasicMove is incorrect\n");
    assert(correct_nonbasicMove);
    return_status = BeersDebugStatus::kLogicalError;
  }
  return return_status;
}

BeersDebugStatus HEkk::debugBasisConsistent() const {
  // Cheap analysis of a Simplex basis, checking vector sizes, numbers
  // of basic/nonbasic variables and non-repetition of basic variables
  if (this->options_->beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  const BeersOptions& options = *(this->options_);
  const BeersLp& lp = this->lp_;
  const SimplexBasis& basis = this->basis_;
  // Check consistency of nonbasicFlag
  if (this->debugNonbasicFlagConsistent() == BeersDebugStatus::kLogicalError) {
    beersLogDev(options.log_options, BeersLogType::kError,
                "nonbasicFlag inconsistent\n");
    return_status = BeersDebugStatus::kLogicalError;
  }
  const bool right_size = (BeersInt)basis.basicIndex_.size() == lp.num_row_;
  // Check consistency of basicIndex
  if (!right_size) {
    beersLogDev(options.log_options, BeersLogType::kError,
                "basicIndex size error\n");
    assert(right_size);
    return_status = BeersDebugStatus::kLogicalError;
  }
  // Use localNonbasicFlag so that duplicate entries in basicIndex can
  // be spotted
  vector<int8_t> localNonbasicFlag = basis.nonbasicFlag_;
  for (BeersInt iRow = 0; iRow < lp.num_row_; iRow++) {
    BeersInt iCol = basis.basicIndex_[iRow];
    BeersInt flag = localNonbasicFlag[iCol];
    // Indicate that this column has been found in basicIndex
    localNonbasicFlag[iCol] = -1;
    if (flag) {
      // Nonzero value for localNonbasicFlag entry means that column is either
      if (flag == kNonbasicFlagTrue) {
        // Nonbasic...
        beersLogDev(options.log_options, BeersLogType::kError,
                    "Entry basicIndex_[%" BEERSINT_FORMAT
                    "] = %" BEERSINT_FORMAT " is not basic\n",
                    iRow, iCol);
      } else {
        // .. or is -1 since it has already been found in basicIndex
        beersLogDev(options.log_options, BeersLogType::kError,
                    "Entry basicIndex_[%" BEERSINT_FORMAT
                    "] = %" BEERSINT_FORMAT " is already basic\n",
                    iRow, iCol);
        assert(flag == -1);
      }
      assert(!flag);
      return_status = BeersDebugStatus::kLogicalError;
    }
  }
  return return_status;
}

BeersDebugStatus HEkk::debugNonbasicFlagConsistent() const {
  if (this->options_->beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  const BeersOptions& options = *(this->options_);
  const BeersLp& lp = this->lp_;
  const SimplexBasis& basis = this->basis_;
  BeersInt numTot = lp.num_col_ + lp.num_row_;
  const bool right_size = (BeersInt)basis.nonbasicFlag_.size() == numTot;
  if (!right_size) {
    beersLogDev(options.log_options, BeersLogType::kError,
                "nonbasicFlag size error\n");
    assert(right_size);
    return_status = BeersDebugStatus::kLogicalError;
  }
  BeersInt num_basic_variables = 0;
  for (BeersInt var = 0; var < numTot; var++) {
    if (basis.nonbasicFlag_[var] == kNonbasicFlagFalse) {
      num_basic_variables++;
    } else {
      assert(basis.nonbasicFlag_[var] == kNonbasicFlagTrue);
    }
  }
  bool right_num_basic_variables = num_basic_variables == lp.num_row_;
  if (!right_num_basic_variables) {
    beersLogDev(options.log_options, BeersLogType::kError,
                "nonbasicFlag has %" BEERSINT_FORMAT ", not %" BEERSINT_FORMAT
                " basic variables\n",
                num_basic_variables, lp.num_row_);
    assert(right_num_basic_variables);
    return_status = BeersDebugStatus::kLogicalError;
  }
  return return_status;
}

BeersDebugStatus HEkk::debugNonbasicMove(const BeersLp* pass_lp) const {
  // Non-trivially expensive check of NonbasicMove
  if (this->options_->beers_debug_level < kBeersDebugLevelCostly)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  const BeersOptions& options = *(this->options_);
  const SimplexBasis& basis = this->basis_;
  BeersInt num_free_variable_move_errors = 0;
  BeersInt num_lower_bounded_variable_move_errors = 0;
  BeersInt num_upper_bounded_variable_move_errors = 0;
  BeersInt num_boxed_variable_move_errors = 0;
  BeersInt num_fixed_variable_move_errors = 0;
  BeersInt num_col;
  BeersInt num_row;
  const bool use_pass_lp = (pass_lp != nullptr);
  if (use_pass_lp) {
    num_col = pass_lp->num_col_;
    num_row = pass_lp->num_row_;
  } else {
    assert(1 == 0);
    num_col = this->lp_.num_col_;
    num_row = this->lp_.num_row_;
  }

  const BeersInt numTot = num_col + num_row;
  bool right_size = (BeersInt)basis.nonbasicMove_.size() == numTot;
  // Check consistency of nonbasicMove
  if (!right_size) {
    beersLogDev(options.log_options, BeersLogType::kError,
                "nonbasicMove size error\n");
    assert(right_size);
    return_status = BeersDebugStatus::kLogicalError;
  }
  double lower;
  double upper;

  for (BeersInt iVar = 0; iVar < numTot; iVar++) {
    if (!basis.nonbasicFlag_[iVar]) continue;
    // Nonbasic variable
    if (use_pass_lp) {
      if (iVar < num_col) {
        lower = pass_lp->col_lower_[iVar];
        upper = pass_lp->col_upper_[iVar];
      } else {
        BeersInt iRow = iVar - num_col;
        lower = -pass_lp->row_upper_[iRow];
        upper = -pass_lp->row_lower_[iRow];
      }
    } else {
      if (iVar < num_col) {
        lower = this->lp_.col_lower_[iVar];
        upper = this->lp_.col_upper_[iVar];
      } else {
        BeersInt iRow = iVar - num_col;
        lower = -this->lp_.row_upper_[iRow];
        upper = -this->lp_.row_lower_[iRow];
      }
    }

    if (beers_isInfinity(upper)) {
      if (beers_isInfinity(-lower)) {
        // Free
        if (basis.nonbasicMove_[iVar]) {
          num_free_variable_move_errors++;
        }
      } else {
        // Only lower bounded
        if (basis.nonbasicMove_[iVar] != kNonbasicMoveUp) {
          num_lower_bounded_variable_move_errors++;
        }
      }
    } else {
      if (beers_isInfinity(-lower)) {
        // Only upper bounded
        if (basis.nonbasicMove_[iVar] != kNonbasicMoveDn) {
          num_upper_bounded_variable_move_errors++;
        }
      } else {
        // Boxed or fixed
        if (lower != upper) {
          // Boxed
          if (!basis.nonbasicMove_[iVar]) {
            num_boxed_variable_move_errors++;
          }
        } else {
          // Fixed
          if (basis.nonbasicMove_[iVar]) {
            num_fixed_variable_move_errors++;
          }
        }
      }
    }
  }
  BeersInt num_errors =
      num_free_variable_move_errors + num_lower_bounded_variable_move_errors +
      num_upper_bounded_variable_move_errors + num_boxed_variable_move_errors +
      num_fixed_variable_move_errors;

  if (num_errors) {
    beersLogDev(options.log_options, BeersLogType::kError,
                "There are %" BEERSINT_FORMAT
                " nonbasicMove errors: %" BEERSINT_FORMAT
                " free; %" BEERSINT_FORMAT " lower; %" BEERSINT_FORMAT
                " upper; %" BEERSINT_FORMAT
                " "
                "boxed; %" BEERSINT_FORMAT " fixed\n",
                num_errors, num_free_variable_move_errors,
                num_lower_bounded_variable_move_errors,
                num_upper_bounded_variable_move_errors,
                num_boxed_variable_move_errors, num_fixed_variable_move_errors);
    assert(num_errors == 0);
    return_status = BeersDebugStatus::kLogicalError;
  }
  return return_status;
}

bool HEkk::debugNlaScalingOk(const BeersLp& lp) const {
  bool ok = true;
  assert(this->status_.has_nla);
  const HSimplexNla& simplex_nla = this->simplex_nla_;
  if (lp.scale_.has_scaling) {
    // The LP has scaling, so ensure that the simplex NLA has its scaling
    void* nla_scale = (void*)simplex_nla.scale_;
    void* lp_scale = (void*)(&lp.scale_);
    ok = nla_scale == lp_scale;
  } else {
    // The LP has no scaling, so ensure that the simplex NLA has no scaling
    ok = !simplex_nla.scale_;
  }
  assert(ok);
  return ok;
}
BeersDebugStatus HEkk::debugNlaCheckInvert(
    const std::string message, const BeersInt alt_debug_level) const {
  assert(this->status_.has_nla);
  return this->simplex_nla_.debugCheckInvert(message, alt_debug_level);
}

BeersDebugStatus HEkk::debugOkForSolve(const SimplexAlgorithm algorithm,
                                       const BeersInt phase) const {
  if (this->options_->beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  const BeersDebugStatus return_status = BeersDebugStatus::kOk;
  const BeersLp& lp = this->lp_;
  const BeersSimplexStatus& status = this->status_;
  const SimplexBasis& basis = this->basis_;
  const BeersOptions& options = *this->options_;
  bool ok;
  // Minimal check - just look at flags. This means we trust them!
  ok = status.has_basis && status.has_ar_matrix && status.has_nla &&
       //       status.has_dual_steepest_edge_weights &&
       status.has_invert;
  if (!ok) {
    if (!status.has_basis)
      beersLogDev(options.log_options, BeersLogType::kError,
                  "Not OK to solve since status.has_basis = "
                  "%" BEERSINT_FORMAT "\n",
                  status.has_basis);
    if (!status.has_ar_matrix)
      beersLogDev(options.log_options, BeersLogType::kError,
                  "Not OK to solve since status.has_ar_matrix = "
                  "%" BEERSINT_FORMAT "\n",
                  status.has_ar_matrix);
    if (!status.has_nla)
      beersLogDev(options.log_options, BeersLogType::kError,
                  "Not OK to solve since status.has_nla "
                  "= %" BEERSINT_FORMAT "\n",
                  status.has_nla);
    if (!status.has_dual_steepest_edge_weights)
      beersLogDev(options.log_options, BeersLogType::kError,
                  "Not OK to solve since "
                  "status.has_dual_steepest_edge_weights = %" BEERSINT_FORMAT
                  "\n",
                  status.has_dual_steepest_edge_weights);
    if (!status.has_invert)
      beersLogDev(options.log_options, BeersLogType::kError,
                  "Not OK to solve since status.has_invert = "
                  "%" BEERSINT_FORMAT "\n",
                  status.has_invert);
  }
  if (this->options_->beers_debug_level < kBeersDebugLevelCostly)
    return return_status;
  // Basis and data check
  if (this->debugBasisConsistent() == BeersDebugStatus::kLogicalError)
    return BeersDebugStatus::kLogicalError;
  // Check work cost, lower, upper and range
  if (!this->debugWorkArraysOk(algorithm, phase))
    return BeersDebugStatus::kLogicalError;
  const BeersInt numTot = lp.num_col_ + lp.num_row_;
  // Check nonbasic move against work cost, lower, upper and range
  for (BeersInt var = 0; var < numTot; ++var) {
    if (basis.nonbasicFlag_[var]) {
      // Nonbasic variable
      if (!this->debugOneNonbasicMoveVsWorkArraysOk(var))
        return BeersDebugStatus::kLogicalError;
    }
  }
  return return_status;
}

bool HEkk::debugWorkArraysOk(const SimplexAlgorithm algorithm,
                             const BeersInt phase) const {
  const BeersLp& lp = this->lp_;
  const BeersSimplexInfo& info = this->info_;
  const BeersOptions& options = *(this->options_);
  bool ok = true;
  // Don't check dual simplex phase 1 bounds or perturbed bounds
  const bool dual_phase1 = algorithm == SimplexAlgorithm::kDual && phase == 1;
  const bool primal_phase1 =
      algorithm == SimplexAlgorithm::kPrimal && phase == 1;
  if (!(dual_phase1 || info.bounds_perturbed)) {
    for (BeersInt col = 0; col < lp.num_col_; ++col) {
      BeersInt var = col;
      if (!beers_isInfinity(-info.workLower_[var])) {
        double lp_lower = info.workLower_[var];
        ok = lp_lower == lp.col_lower_[col];
        if (!ok) {
          beersLogDev(options.log_options, BeersLogType::kError,
                      "For col %" BEERSINT_FORMAT
                      ", info.workLower_ should be %g but is %g\n",
                      col, lp.col_lower_[col], lp_lower);
          return ok;
        }
      }
      if (!beers_isInfinity(info.workUpper_[var])) {
        double lp_upper = info.workUpper_[var];
        ok = lp_upper == lp.col_upper_[col];
        if (!ok) {
          beersLogDev(options.log_options, BeersLogType::kError,
                      "For col %" BEERSINT_FORMAT
                      ", info.workUpper_ should be %g but is %g\n",
                      col, lp.col_upper_[col], lp_upper);
          return ok;
        }
      }
    }
    for (BeersInt row = 0; row < lp.num_row_; ++row) {
      BeersInt var = lp.num_col_ + row;
      if (!beers_isInfinity(-info.workLower_[var])) {
        double lp_lower = info.workLower_[var];
        ok = lp_lower == -lp.row_upper_[row];
        if (!ok) {
          beersLogDev(options.log_options, BeersLogType::kError,
                      "For row %" BEERSINT_FORMAT
                      ", info.workLower_ should be %g but is %g\n",
                      row, -lp.row_upper_[row], lp_lower);
          return ok;
        }
      }
      if (!beers_isInfinity(info.workUpper_[var])) {
        double lp_upper = info.workUpper_[var];
        ok = lp_upper == -lp.row_lower_[row];
        if (!ok) {
          beersLogDev(options.log_options, BeersLogType::kError,
                      "For row %" BEERSINT_FORMAT
                      ", info.workUpper_ should be %g but is %g\n",
                      row, -lp.row_lower_[row], lp_upper);
          return ok;
        }
      }
    }
    const BeersInt numTot = lp.num_col_ + lp.num_row_;
    for (BeersInt var = 0; var < numTot; ++var) {
      ok =
          info.workRange_[var] == (info.workUpper_[var] - info.workLower_[var]);
      if (!ok) {
        beersLogDev(options.log_options, BeersLogType::kError,
                    "For variable %" BEERSINT_FORMAT
                    ", info.workRange_ should be %g = %g - %g "
                    "but is %g\n",
                    var, info.workUpper_[var] - info.workLower_[var],
                    info.workUpper_[var], info.workLower_[var],
                    info.workRange_[var]);
        return ok;
      }
    }
  }
  // Don't check costs against the LP, when using primal simplex in
  // primal phase 1, if the LP is primal infeasible, or if the costs
  // have been changed
  const bool costs_changed = info_.costs_perturbed || info_.costs_shifted;
  if (!(primal_phase1 || this->model_status_ == BeersModelStatus::kInfeasible ||
        costs_changed)) {
    for (BeersInt col = 0; col < lp.num_col_; ++col) {
      BeersInt var = col;
      double work_cost = info.workCost_[var];
      double ok_cost = (BeersInt)lp.sense_ * lp.col_cost_[col];
      ok = work_cost == ok_cost;
      if (!ok) {
        beersLogDev(options.log_options, BeersLogType::kError,
                    "For col %" BEERSINT_FORMAT
                    ", info.workCost_ should be %g but is %g\n",
                    col, ok_cost, info.workCost_[var]);
        return ok;
      }
    }
    for (BeersInt row = 0; row < lp.num_row_; ++row) {
      BeersInt var = lp.num_col_ + row;
      ok = info.workCost_[var] == 0.;
      if (!ok) {
        beersLogDev(options.log_options, BeersLogType::kError,
                    "For row %" BEERSINT_FORMAT
                    ", info.workCost_ should be zero but is %g\n",
                    row, info.workCost_[var]);
        return ok;
      }
    }
  }
  // ok must be true if we reach here
  assert(ok);
  return ok;
}

bool HEkk::debugOneNonbasicMoveVsWorkArraysOk(const BeersInt var) const {
  const BeersLp& lp = this->lp_;
  const BeersSimplexInfo& info = this->info_;
  const SimplexBasis& basis = this->basis_;
  const BeersOptions& options = *(this->options_);
  assert(var >= 0);
  assert(var < lp.num_col_ + lp.num_row_);
  // Make sure we're not checking a basic variable
  if (!basis.nonbasicFlag_[var]) return true;
  bool ok;
  if (!beers_isInfinity(-info.workLower_[var])) {
    if (!beers_isInfinity(info.workUpper_[var])) {
      // Finite lower and upper bounds so nonbasic move depends on whether they
      // are equal
      if (info.workLower_[var] == info.workUpper_[var]) {
        // Fixed variable
        ok = basis.nonbasicMove_[var] == kNonbasicMoveZe;
        if (!ok) {
          beersLogDev(options.log_options, BeersLogType::kError,
                      "Fixed variable %" BEERSINT_FORMAT
                      " (lp.num_col_ = %" BEERSINT_FORMAT
                      ") [%11g, %11g, "
                      "%11g] so nonbasic "
                      "move should be zero but is %" BEERSINT_FORMAT "\n",
                      var, lp.num_col_, info.workLower_[var],
                      info.workValue_[var], info.workUpper_[var],
                      basis.nonbasicMove_[var]);
          return ok;
        }
        ok = info.workValue_[var] == info.workLower_[var];
        if (!ok) {
          beersLogDev(options.log_options, BeersLogType::kError,
                      "Fixed variable %" BEERSINT_FORMAT
                      " (lp.num_col_ = %" BEERSINT_FORMAT
                      ") so "
                      "info.work value should be %g but "
                      "is %g\n",
                      var, lp.num_col_, info.workLower_[var],
                      info.workValue_[var]);
          return ok;
        }
      } else {
        // Boxed variable
        ok = (basis.nonbasicMove_[var] == kNonbasicMoveUp) ||
             (basis.nonbasicMove_[var] == kNonbasicMoveDn);
        if (!ok) {
          beersLogDev(
              options.log_options, BeersLogType::kError,
              "Boxed variable %" BEERSINT_FORMAT
              " (lp.num_col_ = %" BEERSINT_FORMAT
              ") [%11g, %11g, "
              "%11g] range %g so "
              "nonbasic move should be up/down but is  %" BEERSINT_FORMAT "\n",
              var, lp.num_col_, info.workLower_[var], info.workValue_[var],
              info.workUpper_[var], info.workUpper_[var] - info.workLower_[var],
              basis.nonbasicMove_[var]);
          return ok;
        }
        if (basis.nonbasicMove_[var] == kNonbasicMoveUp) {
          ok = info.workValue_[var] == info.workLower_[var];
          if (!ok) {
            beersLogDev(options.log_options, BeersLogType::kError,
                        "Boxed variable %" BEERSINT_FORMAT
                        " (lp.num_col_ = %" BEERSINT_FORMAT
                        ") with "
                        "kNonbasicMoveUp so work "
                        "value should be %g but is %g\n",
                        var, lp.num_col_, info.workLower_[var],
                        info.workValue_[var]);
            return ok;
          }
        } else {
          ok = info.workValue_[var] == info.workUpper_[var];
          if (!ok) {
            beersLogDev(options.log_options, BeersLogType::kError,
                        "Boxed variable %" BEERSINT_FORMAT
                        " (lp.num_col_ = %" BEERSINT_FORMAT
                        ") with "
                        "kNonbasicMoveDn so work "
                        "value should be %g but is %g\n",
                        var, lp.num_col_, info.workUpper_[var],
                        info.workValue_[var]);
            return ok;
          }
        }
      }
    } else {
      // Infinite upper bound
      ok = basis.nonbasicMove_[var] == kNonbasicMoveUp;
      if (!ok) {
        beersLogDev(options.log_options, BeersLogType::kError,
                    "Finite lower bound and infinite upper bound variable "
                    "%" BEERSINT_FORMAT
                    " "
                    "(lp.num_col_ = "
                    "%" BEERSINT_FORMAT
                    ") [%11g, %11g, %11g] so nonbasic move should be "
                    "up=%2" BEERSINT_FORMAT
                    " but is  "
                    "%" BEERSINT_FORMAT "\n",
                    var, lp.num_col_, info.workLower_[var],
                    info.workValue_[var], info.workUpper_[var], kNonbasicMoveUp,
                    basis.nonbasicMove_[var]);
        return ok;
      }
      ok = info.workValue_[var] == info.workLower_[var];
      if (!ok) {
        beersLogDev(
            options.log_options, BeersLogType::kError,
            "Finite lower bound and infinite upper bound variable "
            "%" BEERSINT_FORMAT
            " "
            "(lp.num_col_ = "
            "%" BEERSINT_FORMAT ") so work value should be %g but is %g\n",
            var, lp.num_col_, info.workLower_[var], info.workValue_[var]);
        return ok;
      }
    }
  } else {
    // Infinite lower bound
    if (!beers_isInfinity(info.workUpper_[var])) {
      ok = basis.nonbasicMove_[var] == kNonbasicMoveDn;
      if (!ok) {
        beersLogDev(
            options.log_options, BeersLogType::kError,
            "Finite upper bound and infinite lower bound variable "
            "%" BEERSINT_FORMAT
            " "
            "(lp.num_col_ = "
            "%" BEERSINT_FORMAT
            ") [%11g, %11g, %11g] so nonbasic move should be down but is  "
            "%" BEERSINT_FORMAT "\n",
            var, lp.num_col_, info.workLower_[var], info.workValue_[var],
            info.workUpper_[var], basis.nonbasicMove_[var]);
        return ok;
      }
      ok = info.workValue_[var] == info.workUpper_[var];
      if (!ok) {
        beersLogDev(
            options.log_options, BeersLogType::kError,
            "Finite upper bound and infinite lower bound variable "
            "%" BEERSINT_FORMAT
            " "
            "(lp.num_col_ = "
            "%" BEERSINT_FORMAT ") so work value should be %g but is %g\n",
            var, lp.num_col_, info.workUpper_[var], info.workValue_[var]);
        return ok;
      }
    } else {
      // Infinite upper bound
      ok = basis.nonbasicMove_[var] == kNonbasicMoveZe;
      if (!ok) {
        beersLogDev(options.log_options, BeersLogType::kError,
                    "Free variable %" BEERSINT_FORMAT
                    " (lp.num_col_ = %" BEERSINT_FORMAT
                    ") [%11g, %11g, %11g] "
                    "so nonbasic "
                    "move should be zero but is  %" BEERSINT_FORMAT "\n",
                    var, lp.num_col_, info.workLower_[var],
                    info.workValue_[var], info.workUpper_[var],
                    basis.nonbasicMove_[var]);
        return ok;
      }
      ok = info.workValue_[var] == 0.0;
      if (!ok) {
        beersLogDev(options.log_options, BeersLogType::kError,
                    "Free variable %" BEERSINT_FORMAT
                    " (lp.num_col_ = %" BEERSINT_FORMAT
                    ") so work value should "
                    "be zero but "
                    "is %g\n",
                    var, lp.num_col_, info.workValue_[var]);
        return ok;
      }
    }
  }
  // ok must be true if we reach here
  assert(ok);
  return ok;
}

BeersDebugStatus HEkk::debugNonbasicFreeColumnSet(
    const BeersInt num_free_col, const HSet nonbasic_free_col_set) const {
  const BeersOptions& options = *(this->options_);
  if (options.beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  const BeersLp& lp = this->lp_;
  const BeersSimplexInfo& info = this->info_;
  const SimplexBasis& basis = this->basis_;
  BeersInt num_tot = lp.num_col_ + lp.num_row_;

  // Check the number of free columns
  BeersInt check_num_free_col = 0;
  for (BeersInt iVar = 0; iVar < num_tot; iVar++) {
    if (info.workLower_[iVar] <= -kBeersInf &&
        info.workUpper_[iVar] >= kBeersInf)
      check_num_free_col++;
  }
  if (check_num_free_col != num_free_col) {
    beersLogDev(options.log_options, BeersLogType::kInfo,
                "NonbasicFreeColumnData: Number of free columns should be "
                "%" BEERSINT_FORMAT ", not %" BEERSINT_FORMAT "\n",
                check_num_free_col, num_free_col);
    return BeersDebugStatus::kLogicalError;
  }
  if (!num_free_col) return BeersDebugStatus::kOk;
  // Debug HSet nonbasic_free_col
  bool nonbasic_free_col_ok = nonbasic_free_col_set.debug();
  if (!nonbasic_free_col_ok) {
    beersLogDev(options.log_options, BeersLogType::kInfo,
                "NonbasicFreeColumnData: HSet error\n");
    return BeersDebugStatus::kLogicalError;
  }

  // Check that we have the right number of nonbasic free columns
  const BeersInt& num_nonbasic_free_col = nonbasic_free_col_set.count();
  BeersInt check_num_nonbasic_free_col = 0;
  for (BeersInt iVar = 0; iVar < num_tot; iVar++) {
    bool nonbasic_free = basis.nonbasicFlag_[iVar] == kNonbasicFlagTrue &&
                         info.workLower_[iVar] <= -kBeersInf &&
                         info.workUpper_[iVar] >= kBeersInf;
    if (nonbasic_free) check_num_nonbasic_free_col++;
  }
  if (check_num_nonbasic_free_col != num_nonbasic_free_col) {
    beersLogDev(options.log_options, BeersLogType::kInfo,
                "NonbasicFreeColumnData: Set should have %" BEERSINT_FORMAT
                " entries, not %" BEERSINT_FORMAT "\n",
                check_num_nonbasic_free_col, num_nonbasic_free_col);
    return BeersDebugStatus::kLogicalError;
  }
  // Check that all in the set are nonbasic free columns
  const vector<BeersInt>& nonbasic_free_col_set_entry =
      nonbasic_free_col_set.entry();
  for (BeersInt ix = 0; ix < num_nonbasic_free_col; ix++) {
    BeersInt iVar = nonbasic_free_col_set_entry[ix];
    bool nonbasic_free = basis.nonbasicFlag_[iVar] == kNonbasicFlagTrue &&
                         info.workLower_[iVar] <= -kBeersInf &&
                         info.workUpper_[iVar] >= kBeersInf;
    if (!nonbasic_free) {
      beersLogDev(options.log_options, BeersLogType::kInfo,
                  "NonbasicFreeColumnData: Variable %" BEERSINT_FORMAT
                  " in nonbasic free "
                  "set has nonbasicFlag = %" BEERSINT_FORMAT
                  " and bounds [%g, %g]\n",
                  iVar, basis.nonbasicFlag_[iVar], info.workLower_[iVar],
                  info.workUpper_[iVar]);
      return BeersDebugStatus::kLogicalError;
    }
  }
  return BeersDebugStatus::kOk;
}

BeersDebugStatus HEkk::devDebugDualSteepestEdgeWeights(
    const std::string message) {
  // Possibly force the expensive check for development work
  const bool check_dual_edge_weights = false;  // true;
  if (check_dual_edge_weights) {
    const bool check_all_dual_edge_weights = false;
    const BeersInt alt_debug_level = check_all_dual_edge_weights
                                         ? (BeersInt)kBeersDebugLevelExpensive
                                         : (BeersInt)kBeersDebugLevelCostly;
    //    printf("Performing level %1d check %s for dual steepest edge
    //    weights\n", (int)alt_debug_level, message.c_str());
    return debugDualSteepestEdgeWeights(alt_debug_level);
  } else {
    return debugDualSteepestEdgeWeights();
  }
}

BeersDebugStatus HEkk::debugDualSteepestEdgeWeights(
    const BeersInt alt_debug_level) {
  const BeersInt use_debug_level = alt_debug_level >= 0
                                       ? alt_debug_level
                                       : this->options_->beers_debug_level;
  if (use_debug_level < kBeersDebugLevelCostly)
    return BeersDebugStatus::kNotChecked;
  const BeersLp& lp = this->lp_;
  const BeersInt num_row = lp.num_row_;
  double dual_steepest_edge_weight_norm = 0;
  double dual_steepest_edge_weight_error = 0;
  BeersInt num_check_weight;
  if (use_debug_level < kBeersDebugLevelExpensive) {
    for (BeersInt iRow = 0; iRow < num_row; iRow++) {
      dual_steepest_edge_weight_norm += std::fabs(dual_edge_weight_[iRow]);
    }
    // Just check a few weights
    num_check_weight =
        std::max((BeersInt)1, std::min((BeersInt)10, num_row / 10));
    HVector row_ep;
    row_ep.setup(num_row);
    for (BeersInt iCheck = 0; iCheck < num_check_weight; iCheck++) {
      BeersInt iRow = random_.integer(num_row);
      const double true_weight = computeDualSteepestEdgeWeight(iRow, row_ep);
      dual_steepest_edge_weight_error +=
          std::fabs(this->dual_edge_weight_[iRow] - true_weight);
    }
  } else {
    // Check all weights
    num_check_weight = num_row;
    std::vector<double> updated_dual_edge_weight = this->dual_edge_weight_;
    computeDualSteepestEdgeWeights();
    for (BeersInt iRow = 0; iRow < num_row; iRow++) {
      dual_steepest_edge_weight_norm +=
          std::fabs(this->dual_edge_weight_[iRow]);
      const double error = std::fabs(updated_dual_edge_weight[iRow] -
                                     this->dual_edge_weight_[iRow]);
      dual_steepest_edge_weight_error += error;
    }
    this->dual_edge_weight_ = updated_dual_edge_weight;
  }
  // Now assess the relative error
  assert(dual_steepest_edge_weight_norm > 0);
  double relative_dual_steepest_edge_weight_error =
      dual_steepest_edge_weight_error / dual_steepest_edge_weight_norm;
  const double large_relative_dual_steepest_edge_weight_error = 1e-3;
  if (relative_dual_steepest_edge_weight_error >
      10 * debug_max_relative_dual_steepest_edge_weight_error) {
    beersLogDev(options_->log_options, BeersLogType::kInfo,
                "Call %2d; Tick %8d: ", (int)debug_solve_call_num_,
                debug_initial_build_synthetic_tick_);
    beersLogDev(
        options_->log_options, BeersLogType::kInfo,
        "HEkk::debugDualSteepestEdgeWeights   Iteration %5d: Checked %2d "
        "weights: "
        "error = %10.4g; norm = %10.4g; relative error = %10.4g\n",
        (int)iteration_count_, (int)num_check_weight,
        dual_steepest_edge_weight_error, dual_steepest_edge_weight_norm,
        relative_dual_steepest_edge_weight_error);
    fflush(stdout);
    debug_max_relative_dual_steepest_edge_weight_error =
        relative_dual_steepest_edge_weight_error;
    if (relative_dual_steepest_edge_weight_error >
        large_relative_dual_steepest_edge_weight_error)
      return BeersDebugStatus::kLargeError;
  }
  return BeersDebugStatus::kOk;
}

bool HEkk::debugNoShiftsOrPerturbations() const {
  switch (model_status_) {
    case BeersModelStatus::kOptimal: {
      if (this->info_.costs_shifted || this->info_.costs_perturbed ||
          this->info_.bounds_shifted || this->info_.bounds_perturbed) {
        return false;
      }
      break;
    }
    case BeersModelStatus::kInfeasible: {
      if (this->info_.bounds_shifted || this->info_.bounds_perturbed) {
        return false;
      }
      break;
    }
    case BeersModelStatus::kUnboundedOrInfeasible: {
      if (this->info_.costs_shifted || this->info_.costs_perturbed) {
        return false;
      }
      break;
    }
    default:
      return true;
  }
  return true;
}
