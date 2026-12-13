/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/BeersTableauSeparator.h
 * @brief Class for separating cuts from the LP tableaux rows
 *
 */

#ifndef MIP_BEERS_TABLEAU_SEPARATOR_H_
#define MIP_BEERS_TABLEAU_SEPARATOR_H_

#include "mip/BeersSeparator.h"

/// Helper class to compute single-row relaxations from the current LP
/// relaxation by substituting bounds and aggregating rows
class BeersTableauSeparator : public BeersSeparator {
 private:
  int64_t numTries;

 public:
  void separateLpSolution(BeersLpRelaxation& lpRelaxation,
                          BeersLpAggregator& lpAggregator,
                          BeersTransformedLp& transLp,
                          BeersCutPool& cutpool) override;

  BeersTableauSeparator(const BeersMipSolver& mipsolver)
      : BeersSeparator(mipsolver, kTableauSepaString), numTries(0) {}
};

#endif
