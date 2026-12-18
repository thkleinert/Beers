/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_data/FeatureControlTable.h
 * @brief The table of the feature controls (beers/util/feature_controls.h),
 * one row per control, and the functions derived from it: the option records
 * of the solver options (HighsOptions::initRecords), the values and defaults
 * as option strings and the check of a closed control's values (defined in
 * beers/lp_data/FeatureControlTable.cpp).
 */
#ifndef BEERS_LP_DATA_FEATURE_CONTROL_TABLE_H_
#define BEERS_LP_DATA_FEATURE_CONTROL_TABLE_H_

#include <string>
#include <utility>
#include <vector>

#include "beers/util/feature_controls.h"
#include "util/HighsInt.h"

class OptionRecord;

namespace beers {
  /// The default of bilevel_simplex_solver for the option sets created
  /// from now on in this process: the built-in default ("beers-lp")
  /// unless a test harness pins its whole process to another value before
  /// it creates any (the HiGHS check/ suite pins "highs" in
  /// check/TestMain.cpp, so that it tests the built-in simplex).  Not an
  /// option: no solver entry or environment sets it, and the documented
  /// default (feature_control_default) stays the built-in one.
  void set_simplex_solver_process_default(const std::string& value);

  enum class FeatureControlType
  {
    kBool,
    kMask,   //< HighsInt bit mask, 0 = off
    kString  //< a registered name; the default value is the built-in one
  };

  struct FeatureControl
  {
    const char* name;
    FeatureControlType type;
    bool util::FeatureControlFields::*bool_field;
    HighsInt util::FeatureControlFields::*mask_field;
    std::string util::FeatureControlFields::*string_field;
    HighsInt mask_max;        //< kMask only: the largest valid value
    const char* description;  //< option record text
    /// The environment variable(s) or flag(s) this control replaces,
    /// space-separated.  An environment name listed here is retired: setting
    /// it is an error that names this control (retired_environment_error).
    const char* replaces;
    /// Controls this one needs on (nonzero), space-separated: with one of
    /// them off it has no effect, and the banner says so.  A string control
    /// is named with the value it needs (`name=value`).
    const char* requires;
    /// A parallel control: it acts only when the run has more than one
    /// thread.  An explicit `on` in a single-threaded run is a usage error.
    bool parallel;
    /// kString only: the names the run can use (nullptr: any).  A value not
    /// among them falls back to the default, and the banner says so; for a
    /// `closed` control it is an options error instead.
    std::vector<std::string> (*known_values)();
    /// kString only: known_values is the complete list of values.
    bool closed;
  };

  /// Every control, in the order the options list them.
  const std::vector<FeatureControl>& feature_controls();

  /// The control called `name`, or nullptr.
  const FeatureControl* find_feature_control(const std::string& name);

  /// Pushes one option record per control onto `records`, bound to the
  /// fields of `fields` (HighsOptions::initRecords).
  void register_feature_control_records(std::vector<OptionRecord*>& records,
                                        util::FeatureControlFields& fields);

  /// The value of `control` in `fields`, as an option string ("on", "off",
  /// or the mask in decimal).
  std::string feature_control_value(const util::FeatureControlFields& fields,
                                    const FeatureControl& control);

  /// The default value of `control`, in the same form.
  std::string feature_control_default(const FeatureControl& control);

  /// The simplex solver controls of `fields` by option name, with their
  /// values as option strings: bilevel_simplex_solver and every on/off
  /// control that needs it.  A solver object the solve builds for a
  /// sub-problem takes them from its host, so the LPs inside it are routed
  /// as the host's.
  std::vector<std::pair<std::string, std::string>>
  simplex_solver_controls(const util::FeatureControlFields& fields);

  /// False iff `value` is not one of the values of the closed string
  /// control `control` (an options error); true for any other control.
  bool feature_control_value_allowed(const FeatureControl& control,
                                     const std::string& value);

  /// The values of a closed string control, for an error message:
  /// `"a" or "b"`.
  std::string feature_control_values_text(const FeatureControl& control);

  /// True iff every control has the same value in `a` and `b`.
  bool feature_controls_equal(const util::FeatureControlFields& a,
                              const util::FeatureControlFields& b);
}  // namespace beers

#endif  // BEERS_LP_DATA_FEATURE_CONTROL_TABLE_H_
