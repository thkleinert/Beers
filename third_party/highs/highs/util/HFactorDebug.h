/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/HFactorDebug.h
 * @brief
 */
#ifndef UTIL_HFACTORDEBUG_H_
#define UTIL_HFACTORDEBUG_H_

#include <vector>

#include "lp_data/BeersOptions.h"

using std::vector;

void debugReportRankDeficiency(
    const BeersInt call_id, const BeersInt beers_debug_level,
    const BeersLogOptions& log_options, const BeersInt num_row,
    const vector<BeersInt>& permute, const vector<BeersInt>& iwork,
    const BeersInt* basic_index, const BeersInt rank_deficiency,
    const vector<BeersInt>& row_with_no_pivot,
    const vector<BeersInt>& col_with_no_pivot);

void debugReportRankDeficientASM(
    const BeersInt beers_debug_level, const BeersLogOptions& log_options,
    const BeersInt num_row, const vector<BeersInt>& mc_start,
    const vector<BeersInt>& mc_count_a, const vector<BeersInt>& mc_index,
    const vector<double>& mc_value, const vector<BeersInt>& iwork,
    const BeersInt rank_deficiency, const vector<BeersInt>& col_with_no_pivot,
    const vector<BeersInt>& row_with_no_pivot);

void debugReportMarkSingC(const BeersInt call_id,
                          const BeersInt beers_debug_level,
                          const BeersLogOptions& log_options,
                          const BeersInt num_row, const vector<BeersInt>& iwork,
                          const BeersInt* basic_index);

void debugLogRankDeficiency(const BeersInt beers_debug_level,
                            const BeersLogOptions& log_options,
                            const BeersInt rank_deficiency,
                            const BeersInt basis_matrix_num_el,
                            const BeersInt invert_num_el,
                            const BeersInt& kernel_dim,
                            const BeersInt kernel_num_el, const BeersInt nwork);

void debugPivotValueAnalysis(const BeersInt beers_debug_level,
                             const BeersLogOptions& log_options,
                             const BeersInt num_row,
                             const vector<double>& u_pivot_value);

#endif  // UTIL_HFACTORDEBUG_H_
