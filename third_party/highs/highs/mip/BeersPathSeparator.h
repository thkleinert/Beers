/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/BeersPathSeparator.h
 * @brief Class for separating cuts from heuristically aggregating rows from the
 * LP to identify path's in a network
 *
 */

#ifndef MIP_BEERS_PATH_SEPARATOR_H_
#define MIP_BEERS_PATH_SEPARATOR_H_

#include "mip/BeersMipSolver.h"
#include "mip/BeersSeparator.h"
#include "util/BeersRandom.h"

/// Helper class to compute single-row relaxations from the current LP
/// relaxation by substituting bounds and aggregating rows
class BeersPathSeparator : public BeersSeparator {
 private:
  BeersRandom randgen;

 public:
  void separateLpSolution(BeersLpRelaxation& lpRelaxation,
                          BeersLpAggregator& lpAggregator,
                          BeersTransformedLp& transLp,
                          BeersCutPool& cutpool) override;

  BeersPathSeparator(const BeersMipSolver& mipsolver)
      : BeersSeparator(mipsolver, kPathAggrSepaString) {
    randgen.initialise(mipsolver.options_mip_->random_seed);
  }
};

#endif
