/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/BeersRedcostFixing.h
 * @brief reduced cost fixing using the current cutoff bound
 */

#ifndef BEERS_REDCOST_FIXING_H_
#define BEERS_REDCOST_FIXING_H_

#include <map>
#include <vector>

#include "BeersConflictPool.h"
#include "mip/BeersDomainChange.h"

class BeersDomain;
class BeersMipSolver;
class BeersLpRelaxation;

class BeersRedcostFixing {
  std::vector<std::multimap<double, BeersInt>> lurkingColUpper;
  std::vector<std::multimap<double, BeersInt>> lurkingColLower;

 public:
  std::vector<std::pair<double, BeersDomainChange>> getLurkingBounds(
      const BeersMipSolver& mipsolver, const BeersDomain& globaldom) const;

  void propagateRootRedcost(const BeersMipSolver& mipsolver);

  static void propagateRedCost(const BeersMipSolver& mipsolver,
                               BeersDomain& localdomain, BeersDomain& globaldom,
                               const BeersLpRelaxation& lp,
                               BeersConflictPool& conflictpool,
                               BeersPseudocost& pseudocost, double upper_limit);

  void addRootRedcost(const BeersMipSolver& mipsolver,
                      const std::vector<double>& lpredcost, double lpobjective);
};

#endif
