/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersInfoDebug.h
 * @brief
 */
#ifndef LP_DATA_BEERS_INFO_DEBUG_H_
#define LP_DATA_BEERS_INFO_DEBUG_H_

#include "lp_data/HStruct.h"
#include "lp_data/BeersInfo.h"
#include "lp_data/BeersLp.h"
#include "lp_data/BeersOptions.h"
// #include "lp_data/BeersLp.h"

BeersDebugStatus debugInfo(const BeersOptions& options, const BeersLp& lp,
                           const BeersBasis& basis,
                           const BeersSolution& solution, const BeersInfo& info,
                           const BeersModelStatus model_status);

BeersDebugStatus debugNoInfo(const BeersInfo& info);

#endif
