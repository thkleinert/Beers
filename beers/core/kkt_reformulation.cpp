// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for KktReformulation (see kkt_reformulation.h):
///         the relaxation gate and the construction of its KktModel.
///
/// @author  Thomas Kleinert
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
            // The message stays one short line: control characters become
            // '?', and a value longer than 32 characters is cut, marked
            // by "...".
            const std::string raw(std::getenv("BEERS_ALLOW_MIP_LP"));
            const std::size_t kShown = 32;
            std::string shown;
            for (std::size_t i = 0; i < raw.size() && i < kShown; ++i)
              {
                const unsigned char c = (unsigned char)raw[i];
                shown += (c < 0x20 || c == 0x7f) ? '?' : raw[i];
              }
            if (raw.size() > kShown) shown += "...";
            why = "BEERS_ALLOW_MIP_LP='" + shown + "' is not understood; ";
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
