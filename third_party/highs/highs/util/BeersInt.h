/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file BeersInt.h
 * @brief The definition for the integer type to use
 */

#ifndef UTIL_BEERS_INT_H_
#define UTIL_BEERS_INT_H_

#include <stdint.h>

#ifdef __cplusplus
#ifndef __STDC_FORMAT_MACROS
#define __STDC_FORMAT_MACROS
#endif
#endif
#include <inttypes.h>

#include "HConfig.h"

#ifdef BEERSINT64
typedef int64_t BeersInt;
typedef uint64_t BeersUInt;
#define BEERSINT_FORMAT PRId64
#else
typedef int BeersInt;
typedef unsigned int BeersUInt;
#define BEERSINT_FORMAT "d"
#endif

#endif
