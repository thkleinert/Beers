/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersInfo.cpp
 * @brief
 */
#include "lp_data/BeersInfo.h"

#include <cassert>

#include "lp_data/BeersOptions.h"

void BeersInfo::invalidate() {
  valid = false;
  mip_node_count = -1;
  simplex_iteration_count = -1;
  ipm_iteration_count = -1;
  crossover_iteration_count = -1;
  basis_validity = kBasisValidityInvalid;
  centring_status = kCentringStatusNone;
  objective_function_value = 0;
  mip_dual_bound = 0;
  mip_gap = kBeersInf;
  max_integrality_violation = kBeersIllegalInfeasibilityMeasure;
  this->invalidateKkt();
  primal_dual_integral = -kBeersInf;
}

void BeersInfo::invalidateKkt() {
  this->invalidatePrimalKkt();
  this->invalidateDualKkt();
}

void BeersInfo::invalidatePrimalKkt() {
  primal_solution_status = kSolutionStatusNone;
  num_primal_infeasibilities = kBeersIllegalInfeasibilityCount;
  max_primal_infeasibility = kBeersIllegalInfeasibilityMeasure;
  sum_primal_infeasibilities = kBeersIllegalInfeasibilityMeasure;
  num_semi_infeasibilities = kBeersIllegalInfeasibilityCount;
  max_semi_infeasibility = kBeersIllegalInfeasibilityMeasure;
  sum_semi_infeasibilities = kBeersIllegalInfeasibilityMeasure;
  num_relative_primal_infeasibilities = kBeersIllegalInfeasibilityCount;
  max_relative_primal_infeasibility = kBeersIllegalInfeasibilityMeasure;
  num_primal_residual_errors = kBeersIllegalResidualCount;
  max_primal_residual_error = kBeersIllegalResidualMeasure;
  num_relative_primal_residual_errors = kBeersIllegalResidualCount;
  max_relative_primal_residual_error = kBeersIllegalResidualMeasure;
  num_complementarity_violations = kBeersIllegalComplementarityCount;
  max_complementarity_violation = kBeersIllegalComplementarityViolation;
  primal_dual_objective_error = kBeersIllegalComplementarityViolation;
}

void BeersInfo::invalidateDualKkt() {
  dual_solution_status = kSolutionStatusNone;
  num_dual_infeasibilities = kBeersIllegalInfeasibilityCount;
  max_dual_infeasibility = kBeersIllegalInfeasibilityMeasure;
  sum_dual_infeasibilities = kBeersIllegalInfeasibilityMeasure;
  num_relative_dual_infeasibilities = kBeersIllegalInfeasibilityCount;
  max_relative_dual_infeasibility = kBeersIllegalInfeasibilityMeasure;
  num_dual_residual_errors = kBeersIllegalResidualCount;
  max_dual_residual_error = kBeersIllegalResidualMeasure;
  num_relative_dual_residual_errors = kBeersIllegalResidualCount;
  max_relative_dual_residual_error = kBeersIllegalResidualMeasure;
  num_complementarity_violations = kBeersIllegalComplementarityCount;
  max_complementarity_violation = kBeersIllegalComplementarityViolation;
  primal_dual_objective_error = kBeersIllegalComplementarityViolation;
}

bool BeersInfo::equal(const BeersInfo& info_) const {
  if (info_.valid != this->valid) return false;
  if (info_.mip_node_count != this->mip_node_count) return false;
  if (info_.simplex_iteration_count != this->simplex_iteration_count)
    return false;
  if (info_.ipm_iteration_count != this->ipm_iteration_count) return false;
  if (info_.crossover_iteration_count != this->crossover_iteration_count)
    return false;
  if (info_.primal_solution_status != this->primal_solution_status)
    return false;
  if (info_.dual_solution_status != this->dual_solution_status) return false;
  if (info_.basis_validity != this->basis_validity) return false;
  if (info_.centring_status != this->centring_status) return false;
  if (info_.objective_function_value != this->objective_function_value)
    return false;
  if (info_.mip_dual_bound != this->mip_dual_bound) return false;
  if (info_.mip_gap != this->mip_gap) return false;
  if (info_.max_integrality_violation != this->max_integrality_violation)
    return false;
  if (info_.num_primal_infeasibilities != this->num_primal_infeasibilities)
    return false;
  if (info_.max_primal_infeasibility != this->max_primal_infeasibility)
    return false;
  if (info_.sum_primal_infeasibilities != this->sum_primal_infeasibilities)
    return false;
  if (info_.num_dual_infeasibilities != this->num_dual_infeasibilities)
    return false;
  if (info_.max_dual_infeasibility != this->max_dual_infeasibility)
    return false;
  if (info_.sum_dual_infeasibilities != this->sum_dual_infeasibilities)
    return false;
  if (info_.num_semi_infeasibilities != this->num_semi_infeasibilities)
    return false;
  if (info_.max_semi_infeasibility != this->max_semi_infeasibility)
    return false;
  if (info_.sum_semi_infeasibilities != this->sum_semi_infeasibilities)
    return false;
  if (info_.num_relative_primal_infeasibilities !=
      this->num_relative_primal_infeasibilities)
    return false;
  if (info_.max_relative_primal_infeasibility !=
      this->max_relative_primal_infeasibility)
    return false;
  if (info_.num_relative_dual_infeasibilities !=
      this->num_relative_dual_infeasibilities)
    return false;
  if (info_.max_relative_dual_infeasibility !=
      this->max_relative_dual_infeasibility)
    return false;
  if (info_.num_primal_residual_errors != this->num_primal_residual_errors)
    return false;
  if (info_.max_primal_residual_error != this->max_primal_residual_error)
    return false;
  if (info_.num_dual_residual_errors != this->num_dual_residual_errors)
    return false;
  if (info_.max_dual_residual_error != this->max_dual_residual_error)
    return false;
  if (info_.num_relative_primal_residual_errors !=
      this->num_relative_primal_residual_errors)
    return false;
  if (info_.max_relative_primal_residual_error !=
      this->max_relative_primal_residual_error)
    return false;
  if (info_.num_relative_dual_residual_errors !=
      this->num_relative_dual_residual_errors)
    return false;
  if (info_.max_relative_dual_residual_error !=
      this->max_relative_dual_residual_error)
    return false;
  if (info_.num_complementarity_violations !=
      this->num_complementarity_violations)
    return false;
  if (info_.max_complementarity_violation !=
      this->max_complementarity_violation)
    return false;
  if (info_.primal_dual_objective_error != this->primal_dual_objective_error)
    return false;
  return true;
}

static std::string infoEntryTypeToString(const BeersInfoType type) {
  if (type == BeersInfoType::kInt64) {
    return "int64_t";
  } else if (type == BeersInfoType::kInt) {
    return "HighsInt";
  } else {
    return "double";
  }
}

InfoStatus getInfoIndex(const BeersLogOptions& report_log_options,
                        const std::string& name,
                        const std::vector<InfoRecord*>& info_records,
                        BeersInt& index) {
  BeersInt num_info = info_records.size();
  for (index = 0; index < num_info; index++)
    if (info_records[index]->name == name) return InfoStatus::kOk;
  beersLogUser(report_log_options, BeersLogType::kError,
               "getInfoIndex: Info \"%s\" is unknown\n", name.c_str());
  return InfoStatus::kUnknownInfo;
}

InfoStatus checkInfo(const BeersLogOptions& report_log_options,
                     const std::vector<InfoRecord*>& info_records) {
  bool error_found = false;
  BeersInt num_info = info_records.size();
  for (BeersInt index = 0; index < num_info; index++) {
    std::string name = info_records[index]->name;
    BeersInfoType type = info_records[index]->type;
    // Check that there are no other info with the same name
    for (BeersInt check_index = 0; check_index < num_info; check_index++) {
      if (check_index == index) continue;
      std::string check_name = info_records[check_index]->name;
      if (check_name == name) {
        beersLogUser(report_log_options, BeersLogType::kError,
                     "checkInfo: Info %" BEERSINT_FORMAT
                     " (\"%s\") has the same name as info %" BEERSINT_FORMAT
                     " \"%s\"\n",
                     index, name.c_str(), check_index, check_name.c_str());
        error_found = true;
      }
    }
    if (type == BeersInfoType::kInt64) {
      // Check int64_t info
      InfoRecordInt64& info = ((InfoRecordInt64*)info_records[index])[0];
      // Check that there are no other info with the same value pointers
      int64_t* value_pointer = info.value;
      for (BeersInt check_index = 0; check_index < num_info; check_index++) {
        if (check_index == index) continue;
        InfoRecordInt64& check_info =
            ((InfoRecordInt64*)info_records[check_index])[0];
        if (check_info.type == BeersInfoType::kInt64) {
          if (check_info.value == value_pointer) {
            beersLogUser(report_log_options, BeersLogType::kError,
                         "checkInfo: Info %" BEERSINT_FORMAT
                         " (\"%s\") has the same value "
                         "pointer as info %" BEERSINT_FORMAT " (\"%s\")\n",
                         index, info.name.c_str(), check_index,
                         check_info.name.c_str());
            error_found = true;
          }
        }
      }
    } else if (type == BeersInfoType::kInt) {
      // Check BeersInt info
      InfoRecordInt& info = ((InfoRecordInt*)info_records[index])[0];
      // Check that there are no other info with the same value pointers
      BeersInt* value_pointer = info.value;
      for (BeersInt check_index = 0; check_index < num_info; check_index++) {
        if (check_index == index) continue;
        InfoRecordInt& check_info =
            ((InfoRecordInt*)info_records[check_index])[0];
        if (check_info.type == BeersInfoType::kInt) {
          if (check_info.value == value_pointer) {
            beersLogUser(report_log_options, BeersLogType::kError,
                         "checkInfo: Info %" BEERSINT_FORMAT
                         " (\"%s\") has the same value "
                         "pointer as info %" BEERSINT_FORMAT " (\"%s\")\n",
                         index, info.name.c_str(), check_index,
                         check_info.name.c_str());
            error_found = true;
          }
        }
      }
    } else if (type == BeersInfoType::kDouble) {
      // Check double info
      InfoRecordDouble& info = ((InfoRecordDouble*)info_records[index])[0];
      // Check that there are no other info with the same value pointers
      double* value_pointer = info.value;
      for (BeersInt check_index = 0; check_index < num_info; check_index++) {
        if (check_index == index) continue;
        InfoRecordDouble& check_info =
            ((InfoRecordDouble*)info_records[check_index])[0];
        if (check_info.type == BeersInfoType::kDouble) {
          if (check_info.value == value_pointer) {
            beersLogUser(report_log_options, BeersLogType::kError,
                         "checkInfo: Info %" BEERSINT_FORMAT
                         " (\"%s\") has the same value "
                         "pointer as info %" BEERSINT_FORMAT " (\"%s\")\n",
                         index, info.name.c_str(), check_index,
                         check_info.name.c_str());
            error_found = true;
          }
        }
      }
    }
  }
  if (error_found) return InfoStatus::kIllegalValue;
  beersLogUser(report_log_options, BeersLogType::kInfo,
               "checkInfo: Info are OK\n");
  return InfoStatus::kOk;
}

#ifndef BEERSINT64
InfoStatus getLocalInfoValue(const BeersLogOptions& report_log_options,
                             const std::string& name, const bool valid,
                             const std::vector<InfoRecord*>& info_records,
                             int64_t& value) {
  BeersInt index;
  InfoStatus status =
      getInfoIndex(report_log_options, name, info_records, index);
  if (status != InfoStatus::kOk) return status;
  if (!valid) return InfoStatus::kUnavailable;
  BeersInfoType type = info_records[index]->type;
  if (type != BeersInfoType::kInt64) {
    beersLogUser(
        report_log_options, BeersLogType::kError,
        "getInfoValue: Info \"%s\" requires value of type %s, not int64_t\n",
        name.c_str(), infoEntryTypeToString(type).c_str());
    return InfoStatus::kIllegalValue;
  }
  InfoRecordInt64 info = ((InfoRecordInt64*)info_records[index])[0];
  value = *info.value;
  return InfoStatus::kOk;
}
#endif

InfoStatus getLocalInfoValue(const BeersLogOptions& report_log_options,
                             const std::string& name, const bool valid,
                             const std::vector<InfoRecord*>& info_records,
                             BeersInt& value) {
  BeersInt index;
  InfoStatus status =
      getInfoIndex(report_log_options, name, info_records, index);
  if (status != InfoStatus::kOk) return status;
  if (!valid) return InfoStatus::kUnavailable;
  BeersInfoType type = info_records[index]->type;
  bool type_ok = type == BeersInfoType::kInt;
  // When BEERSINT64 is "on", value is int64_t and this method is used
  // get BeersInfo values of type BeersInfoType::kInt64
#ifdef BEERSINT64
  type_ok = type_ok || type == BeersInfoType::kInt64;
#endif
  if (!type_ok) {
    std::string illegal_type = "HighsInt";
#ifdef BEERSINT64
    illegal_type += " or int64_t";
#endif
    beersLogUser(
        report_log_options, BeersLogType::kError,
        "getInfoValue: Info \"%s\" requires value of type %s, not %s\n",
        name.c_str(), infoEntryTypeToString(type).c_str(),
        illegal_type.c_str());
    return InfoStatus::kIllegalValue;
  }
  if (type == BeersInfoType::kInt) {
    InfoRecordInt info = ((InfoRecordInt*)info_records[index])[0];
    value = *info.value;
  } else {
    assert(type == BeersInfoType::kInt64);
    InfoRecordInt64 info = ((InfoRecordInt64*)info_records[index])[0];
    value = *info.value;
  }
  return InfoStatus::kOk;
}

InfoStatus getLocalInfoValue(const BeersLogOptions& report_log_options,
                             const std::string& name, const bool valid,
                             const std::vector<InfoRecord*>& info_records,
                             double& value) {
  BeersInt index;
  InfoStatus status =
      getInfoIndex(report_log_options, name, info_records, index);
  if (status != InfoStatus::kOk) return status;
  if (!valid) return InfoStatus::kUnavailable;
  BeersInfoType type = info_records[index]->type;
  if (type != BeersInfoType::kDouble) {
    beersLogUser(
        report_log_options, BeersLogType::kError,
        "getInfoValue: Info \"%s\" requires value of type %s, not double\n",
        name.c_str(), infoEntryTypeToString(type).c_str());
    return InfoStatus::kIllegalValue;
  }
  InfoRecordDouble info = ((InfoRecordDouble*)info_records[index])[0];
  value = *info.value;
  return InfoStatus::kOk;
}

InfoStatus getLocalInfoType(const BeersLogOptions& report_log_options,
                            const std::string& name,
                            const std::vector<InfoRecord*>& info_records,
                            BeersInfoType& type) {
  BeersInt index;
  InfoStatus status =
      getInfoIndex(report_log_options, name, info_records, index);
  if (status != InfoStatus::kOk) return status;
  type = info_records[index]->type;
  return InfoStatus::kOk;
}
