/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file io/HMPSIO.h
 * @brief
 */
#ifndef IO_HMPSIO_H_
#define IO_HMPSIO_H_

#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>

#include "io/Filereader.h"
#include "util/BeersInt.h"

using std::string;
using std::vector;

const BeersInt MPS_ROW_TY_N = 0;
const BeersInt MPS_ROW_TY_E = 1;
const BeersInt MPS_ROW_TY_L = 2;
const BeersInt MPS_ROW_TY_G = 3;
const BeersInt field_1_start = 1;
const BeersInt field_1_width = 2;
const BeersInt field_2_start = 4;
const BeersInt field_2_width = 8;
const BeersInt field_3_start = 14;
const BeersInt field_3_width = 8;
const BeersInt field_4_start = 24;
const BeersInt field_4_width = 12;
const BeersInt field_5_start = 39;
const BeersInt field_5_width = 8;
const BeersInt field_6_start = 49;
const BeersInt field_6_width = 12;

FilereaderRetcode readMps(
    const BeersLogOptions& log_options, const std::string& filename,
    BeersInt mxNumRow, BeersInt mxNumCol, BeersInt& numRow, BeersInt& numCol,
    ObjSense& objSense, double& objOffset, vector<BeersInt>& Astart,
    vector<BeersInt>& Aindex, vector<double>& Avalue, vector<double>& colCost,
    vector<double>& colLower, vector<double>& colUpper,
    vector<double>& rowLower, vector<double>& rowUpper,
    vector<BeersVarType>& integerColumn, std::string& objective_name,
    vector<std::string>& col_names, vector<std::string>& row_names,
    BeersInt& Qdim, vector<BeersInt>& Qstart, vector<BeersInt>& Qindex,
    vector<double>& Qvalue, BeersInt& cost_row_location, bool& warning_issued,
    const BeersInt keep_n_rows = 0);

BeersStatus writeMps(
    const BeersLogOptions& log_options, const std::string& filename,
    const std::string& model_name, const BeersInt& num_row,
    const BeersInt& num_col, const BeersInt& q_dim, const ObjSense& sense,
    const double& offset, const vector<double>& col_cost,
    const vector<double>& col_lower, const vector<double>& col_upper,
    const vector<double>& row_lower, const vector<double>& row_upper,
    const vector<BeersInt>& a_start, const vector<BeersInt>& a_index,
    const vector<double>& a_value, const vector<BeersInt>& q_start,
    const vector<BeersInt>& q_index, const vector<double>& q_value,
    const vector<BeersVarType>& integrality, const std::string& objective_name,
    const vector<std::string>& col_names, const vector<std::string>& row_names,
    const bool use_free_format = true);

bool load_mpsLine(std::istream& file, BeersVarType& integerVar, BeersInt lmax,
                  char* line, char* flag, double* data);

BeersStatus writeModelAsMps(const BeersOptions& options,
                            const std::string& filename,
                            const BeersModel& model, const bool free = true);

#endif /* IO_HMPSIO_H_ */
