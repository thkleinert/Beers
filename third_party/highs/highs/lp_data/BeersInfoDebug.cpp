/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersInfoDebug.cpp
 * @brief
 */
#include "lp_data/BeersInfoDebug.h"

BeersDebugStatus debugInfo(const BeersOptions& options, const BeersLp& lp,
                           const BeersBasis& basis,
                           const BeersSolution& solution, const BeersInfo& info,
                           const BeersModelStatus model_status) {
  if (options.beers_debug_level < kBeersDebugLevelCheap)
    return BeersDebugStatus::kNotChecked;
  BeersDebugStatus return_status = BeersDebugStatus::kOk;
  BeersDebugStatus call_status;

  const bool have_info = info.valid;
  const bool have_primal_solution = solution.value_valid;
  const bool have_dual_solution = solution.dual_valid;
  const bool have_basis = basis.valid;
  switch (model_status) {
    case BeersModelStatus::kNotset:
    case BeersModelStatus::kLoadError:
    case BeersModelStatus::kModelError:
    case BeersModelStatus::kPresolveError:
    case BeersModelStatus::kSolveError:
    case BeersModelStatus::kPostsolveError:
    case BeersModelStatus::kModelEmpty:
    case BeersModelStatus::kMemoryLimit:
      // Should have no info, so check this and return
      assert(!have_primal_solution);
      assert(!have_dual_solution);
      assert(!have_basis);
      call_status = debugNoInfo(info);
      if (call_status != BeersDebugStatus::kOk) return_status = call_status;
      return return_status;
    case BeersModelStatus::kOptimal:
    case BeersModelStatus::kInfeasible:
    case BeersModelStatus::kUnbounded:
    case BeersModelStatus::kObjectiveBound:
    case BeersModelStatus::kObjectiveTarget:
    case BeersModelStatus::kUnboundedOrInfeasible:
    case BeersModelStatus::kTimeLimit:
    case BeersModelStatus::kIterationLimit:
    case BeersModelStatus::kSolutionLimit:
    case BeersModelStatus::kInterrupt:
    case BeersModelStatus::kBeersInterrupt:
    case BeersModelStatus::kMemoryStop:
    case BeersModelStatus::kUnknown:
      // Should have info
      assert(have_info == true);
      if (have_primal_solution) {
        if (info.num_primal_infeasibilities < 0) {
          beersLogDev(options.log_options, BeersLogType::kError,
                      "Have primal solution but num_primal_infeasibilities = "
                      "%" BEERSINT_FORMAT "\n",
                      info.num_primal_infeasibilities);
          return BeersDebugStatus::kLogicalError;
        } else if (info.num_primal_infeasibilities == 0) {
          if (info.primal_solution_status != kSolutionStatusFeasible) {
            beersLogDev(options.log_options, BeersLogType::kError,
                        "Have primal solution and no infeasibilities but "
                        "primal status = %" BEERSINT_FORMAT "\n",
                        info.primal_solution_status);
            return BeersDebugStatus::kLogicalError;
          }
        } else {
          if (info.primal_solution_status != kSolutionStatusInfeasible) {
            beersLogDev(options.log_options, BeersLogType::kError,
                        "Have primal solution and infeasibilities but primal "
                        "status = %" BEERSINT_FORMAT "\n",
                        info.primal_solution_status);
            return BeersDebugStatus::kLogicalError;
          }
        }
      } else {
        if (info.primal_solution_status != kSolutionStatusNone) {
          beersLogDev(
              options.log_options, BeersLogType::kError,
              "Have no primal solution but primal status = %" BEERSINT_FORMAT
              "\n",
              info.primal_solution_status);
          return BeersDebugStatus::kLogicalError;
        }
      }
      if (have_dual_solution) {
        if (info.num_dual_infeasibilities < 0) {
          beersLogDev(options.log_options, BeersLogType::kError,
                      "Have dual solution but num_dual_infeasibilities = "
                      "%" BEERSINT_FORMAT "\n",
                      info.num_dual_infeasibilities);
          return BeersDebugStatus::kLogicalError;
        } else if (info.num_dual_infeasibilities == 0) {
          if (info.dual_solution_status != kSolutionStatusFeasible) {
            beersLogDev(options.log_options, BeersLogType::kError,
                        "Have dual solution and no infeasibilities but dual "
                        "status = %" BEERSINT_FORMAT "\n",
                        info.dual_solution_status);
            return BeersDebugStatus::kLogicalError;
          }
        } else {
          if (info.dual_solution_status != kSolutionStatusInfeasible) {
            beersLogDev(options.log_options, BeersLogType::kError,
                        "Have dual solution and infeasibilities but dual "
                        "status = %" BEERSINT_FORMAT "\n",
                        info.dual_solution_status);
            return BeersDebugStatus::kLogicalError;
          }
        }
      } else {
        if (info.dual_solution_status != kSolutionStatusNone) {
          beersLogDev(
              options.log_options, BeersLogType::kError,
              "Have no dual solution but dual status = %" BEERSINT_FORMAT "\n",
              info.dual_solution_status);
          return BeersDebugStatus::kLogicalError;
        }
      }
      break;
    default:
      // All cases should have been considered so assert on reaching here
      assert(1 == 0);
  }

  return return_status;
}

BeersDebugStatus debugNoInfo(const BeersInfo& info) {
  BeersInfo no_info;
  no_info.invalidate();
  bool error_found = false;
  const std::vector<InfoRecord*>& info_records = info.records;
  const std::vector<InfoRecord*>& no_info_records = no_info.records;
  BeersInt num_info = info_records.size();
  for (BeersInt index = 0; index < num_info; index++) {
    BeersInfoType type = info_records[index]->type;
    if (type == BeersInfoType::kInt64) {
      int v0 = (int)*(((InfoRecordInt64*)info_records[index])[0].value);
      int v1 = (int)*(((InfoRecordInt64*)info_records[index])[0].value);
      if (v0 != v1)
        printf("debugNoInfo: Index %" BEERSINT_FORMAT " has %d != %d \n", index,
               v0, v1);
      error_found = (*(((InfoRecordInt64*)info_records[index])[0].value) !=
                     *(((InfoRecordInt64*)no_info_records[index])[0].value)) ||
                    error_found;
    } else if (type == BeersInfoType::kInt) {
      int v0 = (int)*(((InfoRecordInt*)info_records[index])[0].value);
      int v1 = (int)*(((InfoRecordInt*)info_records[index])[0].value);
      if (v0 != v1)
        printf("debugNoInfo: Index %" BEERSINT_FORMAT " has %d != %d \n", index,
               v0, v1);
      error_found = (*(((InfoRecordInt*)info_records[index])[0].value) !=
                     *(((InfoRecordInt*)no_info_records[index])[0].value)) ||
                    error_found;
    } else if (type == BeersInfoType::kDouble) {
      double v0 = (double)*(((InfoRecordDouble*)info_records[index])[0].value);
      double v1 = (double)*(((InfoRecordDouble*)info_records[index])[0].value);
      if (v0 != v1)
        printf("debugNoInfo: Index %" BEERSINT_FORMAT " has %g != %g \n", index,
               v0, v1);
      error_found = (*(((InfoRecordDouble*)info_records[index])[0].value) !=
                     *(((InfoRecordDouble*)no_info_records[index])[0].value)) ||
                    error_found;
    } else {
      assert(1 == 0);
    }
  }
  error_found = (info.valid != no_info.valid) || error_found;
  if (error_found) return BeersDebugStatus::kLogicalError;
  return BeersDebugStatus::kOk;
}
