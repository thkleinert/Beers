/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/LpRelaxationScratch.h
 * @brief The work buffers and the derived cache of an LP relaxation's own
 * members: contents are rebuilt by the member that uses them, so a copy of
 * the relaxation keeps none of them.
 */
#ifndef BEERS_BNB_LP_RELAXATION_SCRATCH_H_
#define BEERS_BNB_LP_RELAXATION_SCRATCH_H_

#include <vector>

#include "beers/lp_iface/LpSolverTypes.h"
#include "util/HighsInt.h"
#include "util/HighsSparseMatrix.h"

namespace beers {
namespace bnb {

struct LpRelaxationScratch {
  // computeBasicDegenerateDuals: candidate columns (~col for the upper side)
  std::vector<HighsInt> degenerate_cands;
  // resolveLp's objective sum: the columns with a nonzero cost and
  // the costs they were taken from (rebuilt when the costs change).
  std::vector<HighsInt> obj_nonzero_cols;
  std::vector<double> obj_cost_copy;
  // The buffers the const members fill are mutable.
  // getMatrixView's column-wise copy of a row-wise matrix.
  mutable HighsSparseMatrix matrix;
  // computeLPDegneracy's basis statuses.
  mutable std::vector<LpBasisStatus> degeneracy_cstat, degeneracy_rstat;

  // What a copy of the relaxation keeps: nothing.
  static LpRelaxationScratch keptByCopy(const LpRelaxationScratch&) {
    return LpRelaxationScratch();
  }
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_LP_RELAXATION_SCRATCH_H_
