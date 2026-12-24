// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicOptions::resolve (see heuristic_options.h).
// -----------------------------------------------------------------------------

#include <beers/core/heuristic_options.h>

#include <beers/util/env_snapshot.h>

#include <algorithm>

namespace beers::core
{
HeuristicOptions
HeuristicOptions::resolve(const PadmRootOptions& padm,
                          const util::FeatureControlFields& features,
                          const Highs& model)
      {
        HeuristicOptions o;
        o.padm_root = padm;
        o.features = features;
        model.getOptionValue("mip_feasibility_tolerance", o.feasibility_tol);
        model.getOptionValue("mip_rel_gap", o.rel_gap);
        model.getOptionValue("mip_abs_gap", o.abs_gap);
        double inf = kHighsInf;
        if (model.getOptionValue("infinite_bound", inf)
            != HighsStatus::kOk || !(inf > 0.0))
          inf = kHighsInf;
        o.value_limit = inf;
        // The settings that change the search, as the solve read them.
        const ::beers::util::EnvSnapshot env = ::beers::util::env_snapshot();
        o.limits.dvs_cap = Real(env.dvs_time);
        o.node_heur_dry_max = std::max(0, env.node_heur_dry_max);
        o.padm_probe = Real(env.padm_probe);
        o.padm_lanes_sequential = features.bilevel_padm_lanes
          && env.test_padm_lanes_sequential;
        return o;
      }

} // namespace beers::core
