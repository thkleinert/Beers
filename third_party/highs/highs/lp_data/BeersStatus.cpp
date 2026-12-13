/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "lp_data/BeersStatus.h"

#include <cassert>

std::string beersStatusToString(BeersStatus status) {
  switch (status) {
    case BeersStatus::kOk:
      return "OK";
    case BeersStatus::kWarning:
      return "Warning";
    case BeersStatus::kError:
      return "Error";
    default:
      assert(1 == 0);
      return "Unrecognised HiGHS status";
  }
}

BeersStatus interpretCallStatus(const BeersLogOptions log_options,
                                const BeersStatus call_status,
                                const BeersStatus from_return_status,
                                const std::string& message) {
  BeersStatus to_return_status;
  to_return_status = worseStatus(call_status, from_return_status);
  if (call_status != BeersStatus::kOk)
    beersLogDev(log_options, BeersLogType::kWarning,
                "%s return of HighsStatus::%s\n", message.c_str(),
                beersStatusToString(call_status).c_str());
  return to_return_status;
}

BeersStatus worseStatus(const BeersStatus status0, const BeersStatus status1) {
  BeersStatus return_status = BeersStatus::kError;
  if (status0 == BeersStatus::kError || status1 == BeersStatus::kError)
    return_status = BeersStatus::kError;
  else if (status0 == BeersStatus::kWarning || status1 == BeersStatus::kWarning)
    return_status = BeersStatus::kWarning;
  else
    return_status = BeersStatus::kOk;
  return return_status;
}
