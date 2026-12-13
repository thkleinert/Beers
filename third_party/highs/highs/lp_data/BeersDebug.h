/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersDebug.h
 * @brief
 */
#ifndef SIMPLEX_BEERSDEBUG_H_
#define SIMPLEX_BEERSDEBUG_H_

#include <string>
#include <vector>

#include "io/BeersIO.h"
#include "lp_data/HConst.h"
#include "lp_data/BeersStatus.h"

// #include "lp_data/BeersOptions.h"

BeersStatus debugDebugToBeersStatus(const BeersDebugStatus debug_status);

BeersDebugStatus debugWorseStatus(const BeersDebugStatus status0,
                                  const BeersDebugStatus status1);

bool debugVectorRightSize(const std::vector<double>& v,
                          const BeersInt right_size);

bool debugVectorRightSize(const std::vector<BeersInt>& v,
                          const BeersInt right_size);

#endif  // SIMPLEX_BEERSDEBUG_H_
