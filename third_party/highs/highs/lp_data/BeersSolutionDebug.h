/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersSolutionDebug.h
 * @brief
 */
#ifndef SIMPLEX_BEERSSOLUTIONDEBUG_H_
#define SIMPLEX_BEERSSOLUTIONDEBUG_H_

#include "lp_data/BeersInfo.h"
#include "lp_data/BeersLp.h"
#include "lp_data/BeersOptions.h"
#include "lp_data/BeersSolution.h"

BeersDebugStatus debugBeersLpSolution(const std::string& message,
                                      const BeersLpSolverObject& solver_object);

BeersDebugStatus debugBeersSolution(const string message,
                                    const BeersOptions& options,
                                    const BeersModel& model,
                                    const BeersSolution& solution,
                                    const BeersBasis& basis);

BeersDebugStatus debugBeersSolution(
    const string message, const BeersOptions& options, const BeersModel& model,
    const BeersSolution& solution, const BeersBasis& basis,
    const BeersModelStatus model_status, const BeersInfo& info);

BeersDebugStatus debugBeersSolution(
    const std::string& message, const BeersOptions& options, const BeersLp& lp,
    const BeersHessian& hessian, const BeersSolution& solution,
    const BeersBasis& basis, const BeersModelStatus model_status,
    const BeersInfo& beers_info, const bool check_model_status_and_beers_info);

void debugReportBeersSolution(const string message,
                              const BeersLogOptions& log_options,
                              const BeersInfo& beers_info,
                              const BeersModelStatus model_status);

BeersDebugStatus debugBasisRightSize(const BeersOptions& options,
                                     const BeersLp& lp,
                                     const BeersBasis& basis);

BeersDebugStatus debugPrimalSolutionRightSize(const BeersOptions& options,
                                              const BeersLp& lp,
                                              const BeersSolution& solution);

BeersDebugStatus debugDualSolutionRightSize(const BeersOptions& options,
                                            const BeersLp& lp,
                                            const BeersSolution& solution);

BeersDebugStatus debugBeersBasisConsistent(const BeersOptions& options,
                                           const BeersLp& lp,
                                           const BeersBasis& basis);

// Methods below are not called externally

BeersDebugStatus debugAnalysePrimalDualErrors(
    const BeersOptions& options, BeersPrimalDualErrors& primal_dual_errors);

BeersDebugStatus debugCompareBeersInfo(const BeersOptions& options,
                                       const BeersInfo& beers_info0,
                                       const BeersInfo& beers_info1);
BeersDebugStatus debugCompareBeersInfoObjective(const BeersOptions& options,
                                                const BeersInfo& beers_info0,
                                                const BeersInfo& beers_info1);
BeersDebugStatus debugCompareBeersInfoStatus(const BeersOptions& options,
                                             const BeersInfo& beers_info0,
                                             const BeersInfo& beers_info1);
BeersDebugStatus debugCompareBeersInfoInfeasibility(
    const BeersOptions& options, const BeersInfo& beers_info0,
    const BeersInfo& beers_info1);

BeersDebugStatus debugCompareBeersInfoDouble(const string name,
                                             const BeersOptions& options,
                                             const double v0, const double v1);

BeersDebugStatus debugCompareBeersInfoInteger(const string name,
                                              const BeersOptions& options,
                                              const BeersInt v0,
                                              const BeersInt v1);

#endif  // SIMPLEX_BEERSSOLUTIONDEBUG_H_
