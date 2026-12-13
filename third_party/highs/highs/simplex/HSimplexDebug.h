/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HSimplexDebug.h
 * @brief
 */
#ifndef SIMPLEX_HSIMPLEXDEBUG_H_
#define SIMPLEX_HSIMPLEXDEBUG_H_

#include <set>

#include "lp_data/BeersLpSolverObject.h"

// Methods for Ekk

void debugDualChuzcFailNorms(
    const BeersInt workCount,
    const std::vector<std::pair<BeersInt, double>>& workData,
    double& workDataNorm, const BeersInt numVar, const double* workDual,
    double& workDualNorm);

BeersDebugStatus debugDualChuzcFailQuad0(
    const BeersOptions& options, const BeersInt workCount,
    const std::vector<std::pair<BeersInt, double>>& workData,
    const BeersInt numVar, const double* workDual, const double selectTheta,
    const double remainTheta, const bool force = false);

BeersDebugStatus debugDualChuzcFailQuad1(
    const BeersOptions& options, const BeersInt workCount,
    const std::vector<std::pair<BeersInt, double>>& workData,
    const BeersInt numVar, const double* workDual, const double selectTheta,
    const bool force = false);

BeersDebugStatus debugDualChuzcFailHeap(
    const BeersOptions& options, const BeersInt workCount,
    const std::vector<std::pair<BeersInt, double>>& workData,
    const BeersInt numVar, const double* workDual, const double selectTheta,
    const bool force = false);

BeersDebugStatus debugNonbasicFlagConsistent(const BeersOptions& options,
                                             const BeersLp& lp,
                                             const SimplexBasis& basis);

#endif  // SIMPLEX_HSIMPLEXDEBUG_H_
