// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

#ifndef BEERS_FOLLOWER_UNBOUNDEDNESS_H
#define BEERS_FOLLOWER_UNBOUNDEDNESS_H

#include <chrono>
#include <string>

#include "beers/util/feature_controls.h"
#include "beers/data/instance_data.h"
#include "beers/lp_iface/LpSolverTypes.h"

namespace beers { namespace core {

enum class FollowerUnboundednessOutcome {
  kBoxed,
  kZeroBoxObjective,
  kNoImprovingDirection,
  kImprovingDirection,
  kInconclusive
};

struct FollowerUnboundednessResult {
  FollowerUnboundednessOutcome outcome =
      FollowerUnboundednessOutcome::kInconclusive;
  std::string reason;
  bool lp_solved = false;
  double improvement = 0;
  double work = 0;
};

// Beck et al., Theorem 4.6, in the loader's MAXIMIZE / <= convention.
// Must see ORIGINAL follower rows/bounds, before follower transformations.
// Upper-level presolve may precede it while changing only leader bounds.
// The absolute deadline covers scans, construction, solve and validation.
// `controls`: the run's feature controls; with the node-LP engine the
// engine's auxiliary route answers the direction LP.
FollowerUnboundednessResult check_follower_unboundedness(
    const util::InstanceData& data, int threads,
    std::chrono::steady_clock::time_point deadline,
    double work_limit = kLpInf,
    const util::FeatureControlFields& controls = util::FeatureControlFields());

}}  // namespace beers::core
#endif
