// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The environment variables the solver no longer reads: the names
///         the feature controls replace (their `replaces` lists, the table
///         of FeatureControlTable.h), the names removed with
///         their value fixed in the code, and the names of an old prefix.
///         Part of the check of the environment at each entry point
///         (environment_error, EnvironmentCheck.h).
// -----------------------------------------------------------------------------

#ifndef BEERS_LP_DATA_RETIRED_ENVIRONMENT_H
#define BEERS_LP_DATA_RETIRED_ENVIRONMENT_H 1

#include <set>
#include <string>
#include <vector>

namespace beers {
  /// Environment variables that the solver no longer reads.  Empty when none
  /// is set; otherwise one line per variable that is set, naming its
  /// replacement option, or saying that it was removed and its value fixed,
  /// or, for any other name with an old prefix (renamed_environment_name),
  /// giving its BEERS_ spelling.  The run must stop: an old script that sets
  /// one would otherwise measure the defaults without noticing.
  std::string retired_environment_error();

  /// The same, adding every name it reports to `reported`.
  std::string retired_environment_error(std::set<std::string>& reported);

  /// The environment variables removed without a replacement option (their
  /// value is fixed in the code), which retired_environment_error() refuses
  /// besides the ones in the controls' `replaces` lists.
  const std::vector<std::string>& removed_environment_names();

  /// The BEERS_ spelling of an old name of the solver's environment
  /// variables (one with an old prefix, or one of PADM's two old names),
  /// "" for any other name.
  std::string renamed_environment_name(const std::string& name);

  /// The usage-error line of an option setting the options refuse
  /// (BeersOptions::setOptionValue returned kError): for an option that
  /// Beers added under the mip_ prefix, the name of its bilevel_ option;
  /// otherwise "Error: option: unknown option name or invalid value in
  /// 'name=value'.".  Ends with a newline.
  std::string optionSettingError(const std::string& name,
                                 const std::string& value);
} // namespace beers

#endif // BEERS_LP_DATA_RETIRED_ENVIRONMENT_H
