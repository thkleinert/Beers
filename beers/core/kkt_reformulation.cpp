// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for KktReformulation (see kkt_reformulation.h):
///         the relaxation gate and the construction of its KktModel.
// -----------------------------------------------------------------------------

#include <cstdlib>
#include <utility>

#include <beers/core/kkt_reformulation.h>
#include <beers/core/kkt_model.h>

#include <beers/util/env_flag.hpp>

namespace beers
{
  namespace core
  {
KktReformulation::KktReformulation(std::string mps_filename, std::string aux_filename,
                      RelaxationMode relaxation_mode)
        : model_(new KktModel(std::move(mps_filename), std::move(aux_filename),
                              relaxation_mode))
      {
      }

KktReformulation::KktReformulation(InstanceData data,
                      RelaxationMode relaxation_mode)
        : model_(new KktModel(std::move(data), relaxation_mode))
      {
      }

KktReformulation::~KktReformulation() = default;

bool
KktReformulation::mip_lp_allowed()
      {
        return ::beers::util::beers_env_switch("BEERS_ALLOW_MIP_LP") ==
               ::beers::util::EnvSwitch::kOn;
      }

std::string
KktReformulation::relaxation_refusal(RelaxationMode mode)
      {
        namespace u = ::beers::util;
        if (mode == RelaxationMode::LP_LP) return "";
        if (mode != RelaxationMode::MIP_LP)
          return "relaxation mode " +
                 std::string(mode == RelaxationMode::NONE
                                 ? "NONE"
                                 : std::to_string(static_cast<int>(mode))) +
                 " is not a KKT relaxation (the follower must be "
                 "continuous); use LP_LP";
        const u::EnvSwitch sw = u::beers_env_switch("BEERS_ALLOW_MIP_LP");
        if (sw == u::EnvSwitch::kOn) return "";
        std::string why;
        if (sw == u::EnvSwitch::kInvalid)
          {
            // The message stays one short line (beers_env_quoted).
            why = u::beers_env_quoted("BEERS_ALLOW_MIP_LP",
                                      u::beers_env_value("BEERS_ALLOW_MIP_LP")) +
                  " is not understood; ";
          }
        return why +
               "the mip-lp relaxation is internal and experimental; "
               "set BEERS_ALLOW_MIP_LP=1 to run it";
      }

const KktReformulation::InstanceData&
KktReformulation::instance_data() const
      {
        return model_->instance_data();
      }

RelaxationMode
KktReformulation::relaxation_mode() const
      {
        return model_->relaxation_mode();
      }
  } // namespace core
} // namespace beers
