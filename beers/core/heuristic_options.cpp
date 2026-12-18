// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicOptions::resolve (see heuristic_options.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/heuristic_options.h>

#include <beers/util/env_flag.hpp>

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
        o.limits.dvs_cap = Real(::beers::util::beers_env_number(
          "BEERS_DVS_TIME", double(o.limits.dvs_cap)));
        o.node_heur_dry_max = std::max(
          0, ::beers::util::beers_env_integer("BEERS_NODE_HEUR_DRY_MAX",
                                          o.node_heur_dry_max));
        o.padm_probe = Real(::beers::util::beers_env_number(
          "BEERS_PADM_PROBE", double(o.padm_probe)));
        o.padm_lanes_sequential = features.bilevel_padm_lanes
          && ::beers::util::beers_env_on("BEERS_TEST_PADM_LANES_SEQUENTIAL",
                                         false);
        return o;
      }

} // namespace beers::core
