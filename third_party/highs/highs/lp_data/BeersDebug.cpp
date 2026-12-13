/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersDebug.cpp
 * @brief
 */
#include "lp_data/BeersDebug.h"

#include <algorithm>  // For std::max
#include <cassert>    // For std::max

BeersStatus debugDebugToBeersStatus(const BeersDebugStatus debug_status) {
  switch (debug_status) {
    case BeersDebugStatus::kNotChecked:
    case BeersDebugStatus::kOk:
    case BeersDebugStatus::kSmallError:
      return BeersStatus::kOk;
    case BeersDebugStatus::kWarning:
    case BeersDebugStatus::kLargeError:
      return BeersStatus::kWarning;
    case BeersDebugStatus::kError:
    case BeersDebugStatus::kExcessiveError:
    case BeersDebugStatus::kLogicalError:
      return BeersStatus::kError;
    default:
      return BeersStatus::kOk;
  }
}

BeersDebugStatus debugWorseStatus(const BeersDebugStatus status0,
                                  const BeersDebugStatus status1) {
  return static_cast<BeersDebugStatus>(
      std::max((BeersInt)status0, (BeersInt)status1));
}

bool debugVectorRightSize(const std::vector<double>& v,
                          const BeersInt right_size) {
  const BeersInt v_size = v.size();
  const bool is_right_size = v_size == right_size;
  assert(is_right_size);
  return is_right_size;
}

bool debugVectorRightSize(const std::vector<BeersInt>& v,
                          const BeersInt right_size) {
  const BeersInt v_size = v.size();
  const bool is_right_size = v_size == right_size;
  assert(is_right_size);
  return is_right_size;
}
