/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HSimplex.h
 * @brief
 */
#ifndef SIMPLEX_HSIMPLEX_H_
#define SIMPLEX_HSIMPLEX_H_

#include "lp_data/BeersInfo.h"
#include "lp_data/BeersLp.h"

void appendNonbasicColsToBasis(BeersLp& lp, BeersBasis& beers_basis,
                               BeersInt XnumNewCol);
void appendNonbasicColsToBasis(BeersLp& lp, SimplexBasis& basis,
                               BeersInt XnumNewCol);

void appendBasicRowsToBasis(BeersLp& lp, BeersBasis& beers_basis,
                            BeersInt XnumNewRow);
void appendBasicRowsToBasis(BeersLp& lp, SimplexBasis& basis,
                            BeersInt XnumNewRow);

void getUnscaledInfeasibilities(const BeersOptions& options,
                                const BeersScale& scale,
                                const SimplexBasis& basis,
                                const BeersSimplexInfo& info,
                                BeersInfo& beers_info);

void setSolutionStatus(BeersInfo& beers_info);
// SCALE:

void scaleSimplexCost(const BeersOptions& options, BeersLp& lp,
                      double& cost_scale);

bool isBasisRightSize(const BeersLp& lp, const SimplexBasis& basis);

#endif  // SIMPLEX_HSIMPLEX_H_
