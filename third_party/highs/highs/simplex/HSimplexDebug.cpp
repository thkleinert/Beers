/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HSimplexDebug.cpp
 * @brief
 */

#include "simplex/HSimplexDebug.h"

#include <string>

#include "lp_data/BeersDebug.h"

void debugDualChuzcFailNorms(
    const BeersInt workCount,
    const std::vector<std::pair<BeersInt, double>>& workData,
    double& workDataNorm, const BeersInt numVar, const double* workDual,
    double& workDualNorm) {
  workDataNorm = 0;
  for (BeersInt i = 0; i < workCount; i++) {
    double value = workData[i].second;
    workDataNorm += value * value;
  }
  workDataNorm = sqrt(workDataNorm);
  workDualNorm = 0;
  for (BeersInt iVar = 0; iVar < numVar; iVar++) {
    double value = workDual[iVar];
    workDualNorm += value * value;
  }
  workDualNorm = sqrt(workDualNorm);
}

BeersDebugStatus debugDualChuzcFailQuad0(
    const BeersOptions& options, const BeersInt workCount,
    const std::vector<std::pair<BeersInt, double>>& workData,
    const BeersInt numVar, const double* workDual, const double selectTheta,
    const double remainTheta, const bool force) {
  // Non-trivially expensive assessment of CHUZC failure
  if (options.beers_debug_level < kBeersDebugLevelCostly && !force)
    return BeersDebugStatus::kNotChecked;

  beersLogDev(options.log_options, BeersLogType::kInfo,
              "DualChuzC:     No change in loop 2 so return error\n");
  double workDataNorm;
  double workDualNorm;
  debugDualChuzcFailNorms(workCount, workData, workDataNorm, numVar, workDual,
                          workDualNorm);
  beersLogDev(options.log_options, BeersLogType::kInfo,
              "DualChuzC:     workCount = %" BEERSINT_FORMAT
              "; selectTheta=%g; remainTheta=%g\n",
              workCount, selectTheta, remainTheta);
  beersLogDev(options.log_options, BeersLogType::kInfo,
              "DualChuzC:     workDataNorm = %g; workDualNorm = %g\n",
              workDataNorm, workDualNorm);
  return BeersDebugStatus::kOk;
}

BeersDebugStatus debugDualChuzcFailQuad1(
    const BeersOptions& options, const BeersInt workCount,
    const std::vector<std::pair<BeersInt, double>>& workData,
    const BeersInt numVar, const double* workDual, const double selectTheta,
    const bool force) {
  // Non-trivially expensive assessment of CHUZC failure
  if (options.beers_debug_level < kBeersDebugLevelCostly && !force)
    return BeersDebugStatus::kNotChecked;

  beersLogDev(
      options.log_options, BeersLogType::kInfo,
      "DualChuzC:     No group identified in quad search so return error\n");
  double workDataNorm;
  double workDualNorm;
  debugDualChuzcFailNorms(workCount, workData, workDataNorm, numVar, workDual,
                          workDualNorm);
  beersLogDev(options.log_options, BeersLogType::kInfo,
              "DualChuzC:     workCount = %" BEERSINT_FORMAT
              "; selectTheta=%g\n",
              workCount, selectTheta);
  beersLogDev(options.log_options, BeersLogType::kInfo,
              "DualChuzC:     workDataNorm = %g; workDualNorm = %g\n",
              workDataNorm, workDualNorm);
  return BeersDebugStatus::kOk;
}

BeersDebugStatus debugDualChuzcFailHeap(
    const BeersOptions& options, const BeersInt workCount,
    const std::vector<std::pair<BeersInt, double>>& workData,
    const BeersInt numVar, const double* workDual, const double selectTheta,
    const bool force) {
  // Non-trivially expensive assessment of CHUZC failure
  if (options.beers_debug_level < kBeersDebugLevelCostly && !force)
    return BeersDebugStatus::kNotChecked;

  beersLogDev(options.log_options, BeersLogType::kInfo,
              "DualChuzC:     No entries in heap so return error\n");
  double workDataNorm;
  double workDualNorm;
  debugDualChuzcFailNorms(workCount, workData, workDataNorm, numVar, workDual,
                          workDualNorm);
  beersLogDev(options.log_options, BeersLogType::kInfo,
              "DualChuzC:     workCount = %" BEERSINT_FORMAT
              "; selectTheta=%g\n",
              workCount, selectTheta);
  beersLogDev(options.log_options, BeersLogType::kInfo,
              "DualChuzC:     workDataNorm = %g; workDualNorm = %g\n",
              workDataNorm, workDualNorm);
  return BeersDebugStatus::kOk;
}

BeersDebugStatus debugNonbasicFlagConsistent(const BeersOptions& options,
                                             const BeersLp& lp,
                                             const SimplexBasis& basis) {
  if (options.beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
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
