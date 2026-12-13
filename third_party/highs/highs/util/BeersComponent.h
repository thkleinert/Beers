/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file BeersComponent.h
 * @brief The HiGHS class
 */
#ifndef UTIL_BEERS_COMPONENT_H_
#define UTIL_BEERS_COMPONENT_H_

#include "lp_data/BeersOptions.h"

// BeersComponentData is a placeholder for structs which we will keep after
// run() is done, internally.
struct BeersComponentData {
  bool is_valid = false;
};

// BeersComponentInfo is a placeholder for details we want to query from outside
// of HiGHS like execution information.
struct BeersComponentInfo {
  bool is_valid = false;
};

// BeersComponentOptions is a placeholder for options specific to this component
struct BeersComponentOptions {
  bool is_valid = false;
};

class BeersComponent {
 public:
  virtual void clear() = 0;
  BeersStatus run();

  const BeersComponentInfo& getInfo() { return info_; }
  const BeersComponentOptions& getOptions() { return options_; }

  virtual ~BeersComponent() = default;

 private:
  //  bool has_run_ = false;

  BeersComponentInfo info_;
  BeersComponentData data_;
  BeersComponentOptions options_;
};

#endif
