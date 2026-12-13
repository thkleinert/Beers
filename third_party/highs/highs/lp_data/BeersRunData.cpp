/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersRunData.cpp
 * @brief
 */
#include "lp_data/BeersRunData.h"

#include <cassert>

#include "lp_data/BeersOptions.h"

void BeersRunData::invalidate() {
  valid = false;
  presolved_model_num_col = kBeersIllegalIntMeasure;
  presolved_model_num_row = kBeersIllegalIntMeasure;
  presolved_model_num_nz = kBeersIllegalIntMeasure;
  num_simplex_iterations_after_postsolve = kBeersIllegalIntMeasure;
  presolve_time = kBeersIllegalDoubleMeasure;
  solve_time = kBeersIllegalDoubleMeasure;
  postsolve_time = kBeersIllegalDoubleMeasure;
}

bool BeersRunData::equal(const BeersRunData& run_data_) const {
  if (run_data_.valid != this->valid) return false;

  if (run_data_.presolved_model_num_col != this->presolved_model_num_col)
    return false;
  if (run_data_.presolved_model_num_row != this->presolved_model_num_row)
    return false;
  if (run_data_.presolved_model_num_nz != this->presolved_model_num_nz)
    return false;
  if (run_data_.num_simplex_iterations_after_postsolve !=
      this->num_simplex_iterations_after_postsolve)
    return false;
  if (run_data_.presolve_time != this->presolve_time) return false;
  if (run_data_.solve_time != this->solve_time) return false;
  if (run_data_.postsolve_time != this->postsolve_time) return false;
  return true;
}

static std::string run_dataEntryTypeToString(const BeersRunDataType type) {
  if (type == BeersRunDataType::kInt64) {
    return "int64_t";
  } else if (type == BeersRunDataType::kInt) {
    return "HighsInt";
  } else {
    return "double";
  }
}

RunDataStatus getRunDataIndex(
    const BeersLogOptions& report_log_options, const std::string& name,
    const std::vector<RunDataRecord*>& run_data_records, BeersInt& index) {
  BeersInt num_run_data = run_data_records.size();
  for (index = 0; index < num_run_data; index++)
    if (run_data_records[index]->name == name) return RunDataStatus::kOk;
  beersLogUser(report_log_options, BeersLogType::kError,
               "getRunDataIndex: Run data \"%s\" is unknown\n", name.c_str());
  return RunDataStatus::kUnknownRunData;
}

#ifndef BEERSINT64
RunDataStatus getLocalRunDataValue(
    const BeersLogOptions& report_log_options, const std::string& name,
    const bool valid, const std::vector<RunDataRecord*>& run_data_records,
    int64_t& value) {
  BeersInt index;
  RunDataStatus status =
      getRunDataIndex(report_log_options, name, run_data_records, index);
  if (status != RunDataStatus::kOk) return status;
  if (!valid) return RunDataStatus::kUnavailable;
  BeersRunDataType type = run_data_records[index]->type;
  if (type != BeersRunDataType::kInt64) {
    beersLogUser(report_log_options, BeersLogType::kError,
                 "getRunDataValue: RunData \"%s\" requires value of type %s, "
                 "not int64_t\n",
                 name.c_str(), run_dataEntryTypeToString(type).c_str());
    return RunDataStatus::kIllegalValue;
  }
  RunDataRecordInt64 run_data =
      ((RunDataRecordInt64*)run_data_records[index])[0];
  value = *run_data.value;
  return RunDataStatus::kOk;
}
#endif

RunDataStatus getLocalRunDataValue(
    const BeersLogOptions& report_log_options, const std::string& name,
    const bool valid, const std::vector<RunDataRecord*>& run_data_records,
    BeersInt& value) {
  BeersInt index;
  RunDataStatus status =
      getRunDataIndex(report_log_options, name, run_data_records, index);
  if (status != RunDataStatus::kOk) return status;
  if (!valid) return RunDataStatus::kUnavailable;
  BeersRunDataType type = run_data_records[index]->type;
  bool type_ok = type == BeersRunDataType::kInt;
  // When BEERSINT64 is "on", value is int64_t and this method is used
  // get BeersRunData values of type BeersRunDataType::kInt64
#ifdef BEERSINT64
  type_ok = type_ok || type == BeersRunDataType::kInt64;
#endif
  if (!type_ok) {
    std::string illegal_type = "HighsInt";
#ifdef BEERSINT64
    illegal_type += " or int64_t";
#endif
    beersLogUser(
        report_log_options, BeersLogType::kError,
        "getRunDataValue: RunData \"%s\" requires value of type %s, not %s\n",
        name.c_str(), run_dataEntryTypeToString(type).c_str(),
        illegal_type.c_str());
    return RunDataStatus::kIllegalValue;
  }
  if (type == BeersRunDataType::kInt) {
    RunDataRecordInt run_data = ((RunDataRecordInt*)run_data_records[index])[0];
    value = *run_data.value;
  } else {
    assert(type == BeersRunDataType::kInt64);
    RunDataRecordInt64 run_data =
        ((RunDataRecordInt64*)run_data_records[index])[0];
    value = *run_data.value;
  }
  return RunDataStatus::kOk;
}

RunDataStatus getLocalRunDataValue(
    const BeersLogOptions& report_log_options, const std::string& name,
    const bool valid, const std::vector<RunDataRecord*>& run_data_records,
    double& value) {
  BeersInt index;
  RunDataStatus status =
      getRunDataIndex(report_log_options, name, run_data_records, index);
  if (status != RunDataStatus::kOk) return status;
  if (!valid) return RunDataStatus::kUnavailable;
  BeersRunDataType type = run_data_records[index]->type;
  if (type != BeersRunDataType::kDouble) {
    beersLogUser(report_log_options, BeersLogType::kError,
                 "getRunDataValue: RunData \"%s\" requires value of type %s, "
                 "not double\n",
                 name.c_str(), run_dataEntryTypeToString(type).c_str());
    return RunDataStatus::kIllegalValue;
  }
  RunDataRecordDouble run_data =
      ((RunDataRecordDouble*)run_data_records[index])[0];
  value = *run_data.value;
  return RunDataStatus::kOk;
}

RunDataStatus getLocalRunDataType(
    const BeersLogOptions& report_log_options, const std::string& name,
    const std::vector<RunDataRecord*>& run_data_records,
    BeersRunDataType& type) {
  BeersInt index;
  RunDataStatus status =
      getRunDataIndex(report_log_options, name, run_data_records, index);
  if (status != RunDataStatus::kOk) return status;
  type = run_data_records[index]->type;
  return RunDataStatus::kOk;
}
