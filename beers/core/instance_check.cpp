// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for InstanceCheck (see instance_check.h).
// -----------------------------------------------------------------------------

#include <beers/core/instance_check.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include <beers/data/model_ops.h>

#include "beers/bnb/SideViolation.h"
#include "util/HighsCDouble.h"

namespace beers
{
  namespace core
  {
InstanceCheck::InstanceCheck(const InstanceData& data, bool integer_leaders)
        : data_(data)
        , lower_(data.primal_vars.lbs())
        , upper_(data.primal_vars.ubs())
        , integral_(data.num_primal_vars, false)
        , sense_(data.constraint_sense)
      {
        if (!integer_leaders) return;
        for (int j = 0; j < data.ul_num_primal_vars; ++j)
          {
            const char type = data.primal_vars.type(j);
            integral_[j] = type == ::beers::util::hgs_integer() ||
                           type == ::beers::util::hgs_binary();
          }
      }

InstancePointViolation
InstanceCheck::check(const std::vector<double>& col_value,
                     double tolerance) const
      {
        InstancePointViolation out;
        double worst = 0.0;
        auto note = [&](double& kind, double violation, const char* what,
                        const auto& name) {
          if (!(violation > tolerance)) return;
          kind = std::max(kind, violation);
          if (violation <= worst) return;
          worst = violation;
          char by[40];
          std::snprintf(by, sizeof(by), " by %.3g", violation);
          out.worst = what + name() + by;
        };
        // sideViolation answers 0 for a value that is not a number.
        auto violation = [&](double value, double lower, double upper) {
          return std::isnan(value)
                   ? kHighsInf : sideViolation(value, lower, upper, tolerance);
        };

        const int num_vars = data_.num_primal_vars;
        for (int j = 0; j < num_vars; ++j)
          {
            const double value = col_value[j];
            const auto name = [&] { return data_.primal_vars.name(j); };
            note(out.bound, violation(value, lower_[j], upper_[j]),
                 value < lower_[j] ? "lower bound of " : "upper bound of ", name);
            if (integral_[j])
              note(out.integrality, std::fabs(value - std::round(value)),
                   "integrality of ", name);
          }

        // Compensated sums rounded to doubles, as the activities that
        // BranchAndBound judges a point on.
        std::vector<HighsCDouble> activity(data_.num_primal_constraints, 0.0);
        for (const auto* m : {&data_.A, &data_.B, &data_.C, &data_.D})
          for (int p = 0; p < m->num_nonzeros(); ++p)
            activity[m->row(p)] +=
              HighsCDouble(m->value(p)) * col_value[m->col(p)];
        std::vector<double> side(data_.num_primal_constraints, 0.0);
        for (const auto* rhs : {&data_.a, &data_.b})
          for (int p = 0; p < rhs->num_nonzeros(); ++p)
            side[rhs->index(p)] += rhs->value(p);
        for (int r = 0; r < data_.num_primal_constraints; ++r)
          {
            const bool leader = r < data_.ul_num_primal_constraints;
            const auto number = [&] {
              return std::to_string(
                leader ? r : r - data_.ul_num_primal_constraints);
            };
            const double lower =
              sense_[r] == ::beers::util::hgs_less_equal() ? -kHighsInf : side[r];
            const double upper =
              sense_[r] == ::beers::util::hgs_greater_equal() ? kHighsInf : side[r];
            note(out.row, violation(double(activity[r]), lower, upper),
                 leader ? "leader row " : "follower row ", number);
          }
        return out;
      }

  } // namespace core
} // namespace beers
