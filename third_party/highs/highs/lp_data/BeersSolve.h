/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersSolve.h
 * @brief Class-independent utilities for HiGHS
 */
#ifndef LP_DATA_BEERSSOLVE_H_
#define LP_DATA_BEERSSOLVE_H_

#include "lp_data/BeersModelUtils.h"
BeersStatus solveLp(BeersLpSolverObject& solver_object, const string message);
BeersStatus solveUnconstrainedLp(BeersLpSolverObject& solver_object);
BeersStatus solveUnconstrainedLp(const BeersOptions& options, const BeersLp& lp,
                                 BeersModelStatus& model_status,
                                 BeersInfo& beers_info, BeersSolution& solution,
                                 BeersBasis& basis);
void assessExcessiveObjectiveBoundScaling(const BeersLogOptions log_options,
                                          const BeersModel& model,
                                          BeersUserScaleData& user_scale_data);
bool useIpm(const std::string& solver);
#endif  // LP_DATA_BEERSSOLVE_H_
