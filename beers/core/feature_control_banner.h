// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The feature controls in the configuration banner and the usage
///         check: the rows of the controls a run sets, the controls that
///         have no effect in it, and the usage error of a parallel control
///         switched on in a single-threaded run (derived from the table of
///         beers/lp_data/FeatureControlTable.h).
// -----------------------------------------------------------------------------

#ifndef BEERS_CORE_FEATURE_CONTROL_BANNER_H
#define BEERS_CORE_FEATURE_CONTROL_BANNER_H 1

#include <string>
#include <vector>

#include <beers/lp_data/FeatureControlTable.h>
#include <beers/util/feature_controls.h>

namespace beers { namespace core {
  /// Why a control cannot act in this run (empty when applicable).
  std::string feature_control_inactive_reason(
      const util::FeatureControlFields& fields, const FeatureControl& control,
      int threads);

  /// The verbose banner's Features rows: every control that differs from its
  /// default with its source ((preset) when `from_preset(name)` says so,
  /// else (explicit)), "all defaults" when none does, then the controls
  /// that have no effect in this run, grouped by the reason.  `threads` is
  /// the run's effective thread count.
  std::vector<std::string> feature_control_banner_rows(
      const util::FeatureControlFields& fields, int threads,
      bool (*from_preset)(const std::string& name, const void* ctx),
      const void* ctx);

  /// A usage error for an explicit `on` of a parallel control in a run
  /// with one thread ("" if there is none).  `explicitly_on(name)` says
  /// whether the command line (not a preset) set the control on.
  std::string feature_control_usage_error(
      const util::FeatureControlFields& fields, int threads,
      bool (*explicitly_on)(const std::string& name, const void* ctx),
      const void* ctx);
}} // namespace beers::core

#endif // BEERS_CORE_FEATURE_CONTROL_BANNER_H
