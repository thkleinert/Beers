// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The final check of a reported point against the instance as loaded.
///
///         The bilevel presolve writes the boxes of InstanceData, and
///         everything behind it, the KKT model included, reads the result.
///         This check keeps the boxes, types and row senses from before and
///         tests a point (x, y) on them, on every leader and follower row and
///         on the integrality the relaxation keeps.  It is the safety net for a
///         box or a row that a presolve got wrong.  It does not test that y is
///         optimal for the follower: that is the complementarity check of
///         BranchAndBound.
// -----------------------------------------------------------------------------

#ifndef BEERS_INSTANCE_CHECK_H
#define BEERS_INSTANCE_CHECK_H 1

#include <vector>

#include <beers/data/instance_data.h>

#include "beers/bnb/InstancePointCheck.h"

namespace beers
{
  namespace core
  {

    class InstanceCheck final : public InstancePointCheck
    {
    public:
      using InstanceData = beers::util::InstanceData;

      // Keeps the boxes, types and row senses of `data`, which the bilevel
      // presolve changes (a follower row can become an equation), so it must
      // come before that.  The coefficients and sides of the rows are read from
      // `data` at the check, no presolve writes them; `data` must outlive this
      // object.  integer_leaders: the
      // integer leader columns have to be integral (mip-lp).
      InstanceCheck(const InstanceData& data, bool integer_leaders);

      // The first num_primal_vars entries of `col_value` are (x, y).
      InstancePointViolation
      check(const std::vector<double>& col_value,
            double tolerance) const override;

    private:
      const InstanceData& data_;
      std::vector<double> lower_, upper_;
      std::vector<bool> integral_;  //< the column has to be integral
      std::vector<char> sense_;
    };

  } // namespace core
} // namespace beers

#endif // BEERS_INSTANCE_CHECK_H
