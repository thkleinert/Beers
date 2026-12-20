// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The bilevel problem a Solver solves: the instance read from its
///         MPS/aux pair and the relaxation mode of its KKT reformulation.
///         The KKT model itself (KktModel, kkt_model.h) is internal to the
///         library; this header names it only.
// -----------------------------------------------------------------------------

#ifndef BEERS_KKT_REFORMULATION_H
#define BEERS_KKT_REFORMULATION_H 1

#include <memory>
#include <string>
#include <vector>

#include <beers/data/instance_data.h>
#include <beers/padm/relaxation_mode.h>

namespace beers
{
  namespace core
  {
    using RelaxationMode = beers::padm_heuristic::RelaxationMode;

    class KktModel;  // kkt_model.h, internal to the library

    class KktReformulation
    {
    public:
      using Self = KktReformulation;

      using Real            = double;
      using IntValue        = int;
      using Dimension       = int;
      using Count           = int;
      using Index           = int;

      using RealVector     = std::vector<double>;
      using IndexVector    = std::vector<int>;
      using CountVector    = std::vector<int>;

      using SparseMatrix   = beers::util::SparseMatrix;
      using SparseVector   = beers::util::SparseVector;
      using VariableVector = beers::util::VariableVector;

      using InstanceData   = beers::util::InstanceData;

      // RelaxationMode::LP_LP is the solver's relaxation.  MIP_LP (the
      // leader keeps its integrality) is internal and experimental.  Every
      // later test of the mode is `== LP_LP` or `!= LP_LP`,
      // so the constructor admits LP_LP, MIP_LP only under
      // mip_lp_allowed(), and nothing else: it throws a DefaultException
      // with relaxation_refusal() before the instance load.  The CLI checks
      // first for a plain usage error.
      KktReformulation(std::string mps_filename, std::string aux_filename,
                      RelaxationMode relaxation_mode = RelaxationMode::LP_LP);

      // The same, from an instance already loaded (an InstanceLoader on a
      // model given in memory, as the C API does: beers/c_api/beers_c_api.h).
      explicit KktReformulation(InstanceData data,
                      RelaxationMode relaxation_mode = RelaxationMode::LP_LP);

      // The internal switch for MIP_LP, for development and tests:
      // BEERS_ALLOW_MIP_LP holding an explicit on-value (1, on, true, yes,
      // any nonzero integer; beers_env_switch).  It fails closed: unset, an
      // off-value, the empty string and anything unrecognised refuse.
      static bool mip_lp_allowed();
      // Why the constructor refuses `mode` (one line, no line ending), or ""
      // when it admits it: MIP_LP without the switch (saying so when the
      // switch's value was not understood); NONE or an out-of-range value
      // always, since the KKT reformulation needs a continuous follower and
      // NONE would otherwise run as MIP_LP.
      static std::string relaxation_refusal(RelaxationMode mode);

      ~KktReformulation();

      KktReformulation(const KktReformulation&) = delete;
      KktReformulation& operator=(const KktReformulation&) = delete;

      const InstanceData& instance_data() const;
      RelaxationMode      relaxation_mode() const;

      // The KKT model, for the library's own code (the solver, the
      // heuristics, the tests), which includes kkt_model.h.  Valid while
      // this object lives.
      KktModel&       model()       { return *model_; }
      const KktModel& model() const { return *model_; }

    private:
      std::unique_ptr<KktModel> model_;
    }; // class KktReformulation
  } // namespace core
} // namespace beers

#endif // BEERS_KKT_REFORMULATION_H
