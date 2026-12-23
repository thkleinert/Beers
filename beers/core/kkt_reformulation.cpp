// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for KktReformulation (see kkt_reformulation.h):
///         the relaxation-mode check and the construction of its KktModel.
// -----------------------------------------------------------------------------

#include <utility>

#include <beers/core/kkt_reformulation.h>
#include <beers/core/kkt_model.h>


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

std::string
KktReformulation::relaxation_refusal(RelaxationMode mode)
      {
        if (mode == RelaxationMode::LP_LP || mode == RelaxationMode::MIP_LP)
          return "";
        return "relaxation mode " +
               std::string(mode == RelaxationMode::NONE
                               ? "NONE"
                               : std::to_string(static_cast<int>(mode))) +
               " is not a KKT relaxation (the follower must be "
               "continuous); use LP_LP or MIP_LP";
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
