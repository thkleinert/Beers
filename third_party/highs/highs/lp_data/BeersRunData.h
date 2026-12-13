/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersRunData.h
 * @brief
 */
#ifndef LP_DATA_BEERS_RUN_DATA_H_
#define LP_DATA_BEERS_RUN_DATA_H_

#include <cstring>  // For strchr
#include <vector>

#include "lp_data/HConst.h"
#include "lp_data/BeersStatus.h"

class BeersOptions;

enum class RunDataStatus {
  kOk = 0,
  kUnknownRunData,
  kIllegalValue,
  kUnavailable
};

class RunDataRecord {
 public:
  BeersRunDataType type;
  std::string name;
  std::string description;
  bool advanced;

  RunDataRecord(BeersRunDataType Xtype, std::string Xname,
                std::string Xdescription, bool Xadvanced) {
    this->type = Xtype;
    this->name = Xname;
    this->description = Xdescription;
    this->advanced = Xadvanced;
  }

  virtual ~RunDataRecord() {}
};

class RunDataRecordInt64 : public RunDataRecord {
 public:
  int64_t* value;
  int64_t default_value;
  RunDataRecordInt64(std::string Xname, std::string Xdescription,
                     bool Xadvanced, int64_t* Xvalue_pointer,
                     int64_t Xdefault_value)
      : RunDataRecord(BeersRunDataType::kInt64, Xname, Xdescription,
                      Xadvanced) {
    value = Xvalue_pointer;
    default_value = Xdefault_value;
    *value = default_value;
  }

  virtual ~RunDataRecordInt64() {}
};

class RunDataRecordInt : public RunDataRecord {
 public:
  BeersInt* value;
  BeersInt default_value;
  RunDataRecordInt(std::string Xname, std::string Xdescription, bool Xadvanced,
                   BeersInt* Xvalue_pointer, BeersInt Xdefault_value)
      : RunDataRecord(BeersRunDataType::kInt, Xname, Xdescription, Xadvanced) {
    value = Xvalue_pointer;
    default_value = Xdefault_value;
    *value = default_value;
  }

  virtual ~RunDataRecordInt() {}
};

class RunDataRecordDouble : public RunDataRecord {
 public:
  double* value;
  double default_value;
  RunDataRecordDouble(std::string Xname, std::string Xdescription,
                      bool Xadvanced, double* Xvalue_pointer,
                      double Xdefault_value)
      : RunDataRecord(BeersRunDataType::kDouble, Xname, Xdescription,
                      Xadvanced) {
    value = Xvalue_pointer;
    default_value = Xdefault_value;
    *value = default_value;
  }

  virtual ~RunDataRecordDouble() {}
};

struct BeersRunDataStruct {
  bool valid;
  BeersInt presolved_model_num_col;
  BeersInt presolved_model_num_row;
  BeersInt presolved_model_num_nz;
  BeersInt num_simplex_iterations_after_postsolve;
  double presolve_time;
  double solve_time;
  double postsolve_time;
};

class BeersRunData : public BeersRunDataStruct {
 public:
  BeersRunData() { initRecords(); }

  BeersRunData(const BeersRunData& run_data) {
    initRecords();
    BeersRunDataStruct::operator=(run_data);
  }

  BeersRunData(BeersRunData&& run_data) {
    records = std::move(run_data.records);
    BeersRunDataStruct::operator=(std::move(run_data));
  }

  const BeersRunData& operator=(const BeersRunData& other) {
    if (&other != this) {
      if ((BeersInt)records.size() == 0) initRecords();
      BeersRunDataStruct::operator=(other);
    }
    return *this;
  }

  const BeersRunData& operator=(BeersRunData&& other) {
    if (&other != this) {
      if ((BeersInt)records.size() == 0) initRecords();
      BeersRunDataStruct::operator=(other);
    }
    return *this;
  }

  virtual ~BeersRunData() {
    if (records.size() > 0) deleteRecords();
  }

  void invalidate();
  bool equal(const BeersRunData& run_data_) const;

 private:
  void deleteRecords() {
    for (auto record : records) delete record;
  }

  void initRecords() {
    RunDataRecordInt64* record_int64;
    RunDataRecordInt* record_int;
    RunDataRecordDouble* record_double;
    const bool advanced = false;  // Not used

    record_int = new RunDataRecordInt("presolved_model_num_col",
                                      "Number of columns in presolved model",
                                      advanced, &presolved_model_num_col, 0);
    records.push_back(record_int);

    record_int = new RunDataRecordInt("presolved_model_num_row",
                                      "Number of rows in presolved model",
                                      advanced, &presolved_model_num_row, 0);
    records.push_back(record_int);

    record_int = new RunDataRecordInt("presolved_model_num_nz",
                                      "Number of nonzeros in presolved model",
                                      advanced, &presolved_model_num_nz, 0);
    records.push_back(record_int);

    record_int = new RunDataRecordInt(
        "num_simplex_iterations_after_postsolve",
        "Number of simplex iterations after postsolve", advanced,
        &num_simplex_iterations_after_postsolve, 0);
    records.push_back(record_int);

    record_double = new RunDataRecordDouble("presolve_time", "Presolve time",
                                            advanced, &presolve_time, 0);
    records.push_back(record_double);

    record_double = new RunDataRecordDouble("solve_time", "Solve time",
                                            advanced, &solve_time, 0);
    records.push_back(record_double);

    record_double = new RunDataRecordDouble("postsolve_time", "Postsolve time",
                                            advanced, &postsolve_time, 0);
    records.push_back(record_double);
  }

 public:
  std::vector<RunDataRecord*> records;
};

RunDataStatus getRunDataIndex(
    const BeersLogOptions& report_log_options, const std::string& name,
    const std::vector<RunDataRecord*>& run_data_records, BeersInt& index);

RunDataStatus getLocalRunDataValue(
    const BeersLogOptions& report_log_options, const std::string& name,
    const bool valid, const std::vector<RunDataRecord*>& run_data_records,
    int64_t& value);
RunDataStatus getLocalRunDataValue(
    const BeersLogOptions& report_log_options, const std::string& name,
    const bool valid, const std::vector<RunDataRecord*>& run_data_records,
    BeersInt& value);
RunDataStatus getLocalRunDataValue(
    const BeersLogOptions& report_log_options, const std::string& name,
    const bool valid, const std::vector<RunDataRecord*>& run_data_records,
    double& value);

RunDataStatus getLocalRunDataType(
    const BeersLogOptions& report_log_options, const std::string& name,
    const std::vector<RunDataRecord*>& run_data_records,
    BeersRunDataType& type);

#endif
