/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef LP_DATA_BEERS_STATUS_H_
#define LP_DATA_BEERS_STATUS_H_

#include <string>

#include "io/BeersIO.h"

enum class BeersStatus { kError = -1, kOk = 0, kWarning = 1 };

// Return a string representation of BeersStatus.
std::string beersStatusToString(BeersStatus status);

// Return the maximum of two BeersStatus and possibly report on
// call_status not being BeersStatus::kOk
BeersStatus interpretCallStatus(const BeersLogOptions log_options,
                                const BeersStatus call_status,
                                const BeersStatus from_return_status,
                                const std::string& message = "");

// Return the maximum of two BeersStatus
BeersStatus worseStatus(BeersStatus status0, BeersStatus status1);
#endif
