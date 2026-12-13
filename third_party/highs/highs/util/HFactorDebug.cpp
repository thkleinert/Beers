/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/HFactorDebug.cpp
 * @brief
 */

#include "util/HFactorDebug.h"

#include <algorithm>
#include <cmath>

#include "util/HVector.h"
#include "util/HVectorBase.h"
#include "util/BeersRandom.h"

using std::fabs;
using std::max;
using std::min;

void debugReportRankDeficiency(
    const BeersInt call_id, const BeersInt beers_debug_level,
    const BeersLogOptions& log_options, const BeersInt num_row,
    const vector<BeersInt>& permute, const vector<BeersInt>& iwork,
    const BeersInt* basic_index, const BeersInt rank_deficiency,
    const vector<BeersInt>& row_with_no_pivot,
    const vector<BeersInt>& col_with_no_pivot) {
  if (beers_debug_level == kBeersDebugLevelNone) return;
  if (call_id == 0) {
    if (num_row > 123) return;
    beersLogDev(log_options, BeersLogType::kWarning, "buildRankDeficiency0:");
    beersLogDev(log_options, BeersLogType::kWarning, "\nIndex  ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  i);
    beersLogDev(log_options, BeersLogType::kWarning, "\nPerm   ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  permute[i]);
    beersLogDev(log_options, BeersLogType::kWarning, "\nIwork  ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  iwork[i]);
    beersLogDev(log_options, BeersLogType::kWarning, "\nBaseI  ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  basic_index[i]);
    beersLogDev(log_options, BeersLogType::kWarning, "\n");
  } else if (call_id == 1) {
    if (rank_deficiency > 100) return;
    beersLogDev(log_options, BeersLogType::kWarning, "buildRankDeficiency1:");
    beersLogDev(log_options, BeersLogType::kWarning, "\nIndex  ");
    for (BeersInt i = 0; i < rank_deficiency; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  i);
    beersLogDev(log_options, BeersLogType::kWarning, "\nrow_with_no_pivot  ");
    for (BeersInt i = 0; i < rank_deficiency; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  row_with_no_pivot[i]);
    beersLogDev(log_options, BeersLogType::kWarning, "\ncol_with_no_pivot  ");
    for (BeersInt i = 0; i < rank_deficiency; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  col_with_no_pivot[i]);
    beersLogDev(log_options, BeersLogType::kWarning, "\n");
    if (num_row > 123) return;
    beersLogDev(log_options, BeersLogType::kWarning, "Index  ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  i);
    beersLogDev(log_options, BeersLogType::kWarning, "\nIwork  ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  iwork[i]);
    beersLogDev(log_options, BeersLogType::kWarning, "\n");
  } else if (call_id == 2) {
    if (num_row > 123) return;
    beersLogDev(log_options, BeersLogType::kWarning, "buildRankDeficiency2:");
    beersLogDev(log_options, BeersLogType::kWarning, "\nIndex  ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  i);
    beersLogDev(log_options, BeersLogType::kWarning, "\nPerm   ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  permute[i]);
    beersLogDev(log_options, BeersLogType::kWarning, "\n");
  }
}

void debugReportRankDeficientASM(
    const BeersInt beers_debug_level, const BeersLogOptions& log_options,
    const BeersInt num_row, const vector<BeersInt>& mc_start,
    const vector<BeersInt>& mc_count_a, const vector<BeersInt>& mc_index,
    const vector<double>& mc_value, const vector<BeersInt>& iwork,
    const BeersInt rank_deficiency, const vector<BeersInt>& col_with_no_pivot,
    const vector<BeersInt>& row_with_no_pivot) {
  if (beers_debug_level == kBeersDebugLevelNone) return;
  if (rank_deficiency > 10) return;
  std::vector<double> ASM(rank_deficiency * rank_deficiency, 0);
  for (BeersInt j = 0; j < rank_deficiency; j++) {
    BeersInt ASMcol = col_with_no_pivot[j];
    BeersInt start = mc_start[ASMcol];
    BeersInt end = start + mc_count_a[ASMcol];
    for (BeersInt en = start; en < end; en++) {
      BeersInt ASMrow = mc_index[en];
      BeersInt i = -iwork[ASMrow] - 1;
      if (i < 0 || i >= rank_deficiency) {
        beersLogDev(log_options, BeersLogType::kWarning,
                    "STRANGE: 0 > i = %" BEERSINT_FORMAT " || %" BEERSINT_FORMAT
                    " = i >= rank_deficiency = %" BEERSINT_FORMAT "\n",
                    i, i, rank_deficiency);
      } else {
        if (row_with_no_pivot[i] != ASMrow) {
          beersLogDev(log_options, BeersLogType::kWarning,
                      "STRANGE: %" BEERSINT_FORMAT
                      " = row_with_no_pivot[i] != ASMrow = %" BEERSINT_FORMAT
                      "\n",
                      row_with_no_pivot[i], ASMrow);
        }
        beersLogDev(log_options, BeersLogType::kWarning,
                    "Setting ASM(%2" BEERSINT_FORMAT ", %2" BEERSINT_FORMAT
                    ") = %11.4g\n",
                    i, j, mc_value[en]);
        ASM[i + j * rank_deficiency] = mc_value[en];
      }
    }
  }
  beersLogDev(log_options, BeersLogType::kWarning, "ASM:                    ");
  for (BeersInt j = 0; j < rank_deficiency; j++)
    beersLogDev(log_options, BeersLogType::kWarning, " %11" BEERSINT_FORMAT "",
                j);
  beersLogDev(log_options, BeersLogType::kWarning,
              "\n                        ");
  for (BeersInt j = 0; j < rank_deficiency; j++)
    beersLogDev(log_options, BeersLogType::kWarning, " %11" BEERSINT_FORMAT "",
                col_with_no_pivot[j]);
  beersLogDev(log_options, BeersLogType::kWarning,
              "\n                        ");
  for (BeersInt j = 0; j < rank_deficiency; j++)
    beersLogDev(log_options, BeersLogType::kWarning, "------------");
  beersLogDev(log_options, BeersLogType::kWarning, "\n");
  for (BeersInt i = 0; i < rank_deficiency; i++) {
    beersLogDev(log_options, BeersLogType::kWarning,
                "%11" BEERSINT_FORMAT " %11" BEERSINT_FORMAT "|", i,
                row_with_no_pivot[i]);
    for (BeersInt j = 0; j < rank_deficiency; j++) {
      beersLogDev(log_options, BeersLogType::kWarning, " %11.4g",
                  ASM[i + j * rank_deficiency]);
    }
    beersLogDev(log_options, BeersLogType::kWarning, "\n");
  }
}

void debugReportMarkSingC(const BeersInt call_id,
                          const BeersInt beers_debug_level,
                          const BeersLogOptions& log_options,
                          const BeersInt num_row, const vector<BeersInt>& iwork,
                          const BeersInt* basic_index) {
  if (beers_debug_level == kBeersDebugLevelNone) return;
  if (num_row > 123) return;
  if (call_id == 0) {
    beersLogDev(log_options, BeersLogType::kWarning, "\nMarkSingC1");
    beersLogDev(log_options, BeersLogType::kWarning, "\nIndex  ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  i);
    beersLogDev(log_options, BeersLogType::kWarning, "\niwork  ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  iwork[i]);
    beersLogDev(log_options, BeersLogType::kWarning, "\nBaseI  ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  basic_index[i]);
  } else if (call_id == 1) {
    beersLogDev(log_options, BeersLogType::kWarning, "\nMarkSingC2");
    beersLogDev(log_options, BeersLogType::kWarning, "\nIndex  ");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  i);
    beersLogDev(log_options, BeersLogType::kWarning, "\nNwBaseI");
    for (BeersInt i = 0; i < num_row; i++)
      beersLogDev(log_options, BeersLogType::kWarning, " %2" BEERSINT_FORMAT "",
                  basic_index[i]);
    beersLogDev(log_options, BeersLogType::kWarning, "\n");
  }
}

void debugLogRankDeficiency(
    const BeersInt beers_debug_level, const BeersLogOptions& log_options,
    const BeersInt rank_deficiency, const BeersInt basis_matrix_num_el,
    const BeersInt invert_num_el, const BeersInt& kernel_dim,
    const BeersInt kernel_num_el, const BeersInt nwork) {
  if (beers_debug_level == kBeersDebugLevelNone) return;
  if (!rank_deficiency) return;
  beersLogDev(
      log_options, BeersLogType::kWarning,
      "Rank deficiency %1" BEERSINT_FORMAT ": basis_matrix (%" BEERSINT_FORMAT
      " el); INVERT (%" BEERSINT_FORMAT " el); kernel (%" BEERSINT_FORMAT
      " "
      "dim; %" BEERSINT_FORMAT " el): nwork = %" BEERSINT_FORMAT "\n",
      rank_deficiency, basis_matrix_num_el, invert_num_el, kernel_dim,
      kernel_num_el, nwork);
}

void debugPivotValueAnalysis(const BeersInt beers_debug_level,
                             const BeersLogOptions& log_options,
                             const BeersInt num_row,
                             const vector<double>& u_pivot_value) {
  if (beers_debug_level < kBeersDebugLevelCheap) return;
  double min_pivot = kBeersInf;
  double mean_pivot = 0;
  double max_pivot = 0;
  for (BeersInt iRow = 0; iRow < num_row; iRow++) {
    double abs_pivot = fabs(u_pivot_value[iRow]);
    min_pivot = min(abs_pivot, min_pivot);
    max_pivot = max(abs_pivot, max_pivot);
    mean_pivot += log(abs_pivot);
  }
  mean_pivot = exp(mean_pivot / num_row);
  if (beers_debug_level > kBeersDebugLevelCheap || min_pivot < 1e-8)
    beersLogDev(log_options, BeersLogType::kError,
                "InvertPivotAnalysis: %" BEERSINT_FORMAT
                " pivots: Min %g; Mean "
                "%g; Max %g\n",
                num_row, min_pivot, mean_pivot, max_pivot);
}
