/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/BeersMatrixUtils.h
 * @brief Class-independent utilities for HiGHS
 */
#ifndef UTIL_BEERSMATRIXUTILS_H_
#define UTIL_BEERSMATRIXUTILS_H_

#include <cassert>
#include <vector>

// #include "lp_data/BeersStatus.h"
#include "lp_data/BeersOptions.h"

using std::vector;

BeersStatus assessMatrix(const BeersLogOptions& log_options,
                         const std::string& matrix_name, const BeersInt vec_dim,
                         const BeersInt num_vec, vector<BeersInt>& matrix_start,
                         vector<BeersInt>& matrix_index,
                         vector<double>& matrix_value,
                         const double small_matrix_value,
                         const double large_matrix_value,
                         const bool sum_duplicates = false);

BeersStatus assessMatrix(const BeersLogOptions& log_options,
                         const std::string& matrix_name, const BeersInt vec_dim,
                         const BeersInt num_vec, vector<BeersInt>& matrix_start,
                         vector<BeersInt>& matrix_p_end,
                         vector<BeersInt>& matrix_index,
                         vector<double>& matrix_value,
                         const double small_matrix_value,
                         const double large_matrix_value,
                         const bool sum_duplicates = false);

BeersStatus assessMatrix(
    const BeersLogOptions& log_options, const std::string& matrix_name,
    const BeersInt vec_dim, const BeersInt num_vec, const bool partitioned,
    vector<BeersInt>& matrix_start, vector<BeersInt>& matrix_p_end,
    vector<BeersInt>& matrix_index, vector<double>& matrix_value,
    const double small_matrix_value, const double large_matrix_value,
    const bool sum_duplicates = false);

BeersStatus assessMatrixDimensions(const BeersLogOptions& log_options,
                                   const BeersInt num_vec,
                                   const bool partitioned,
                                   const vector<BeersInt>& matrix_start,
                                   const vector<BeersInt>& matrix_p_end,
                                   const vector<BeersInt>& matrix_index,
                                   const vector<double>& matrix_value);

#endif  // UTIL_BEERSMATRIXUTILS_H_
