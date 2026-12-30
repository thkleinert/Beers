// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Upper-level (leader) presolve for the KKT reformulation.
///
///         Model-level presolve of the leader block BEFORE the KKT
///         reformulation, symmetric to ll_presolve (beers/core/
///         ll_presolve.h) but on the leader side. Reductions are applied by
///         bound PINNING in data_.primal_vars only -- InstanceData is never
///         shrunk structurally, so every downstream index formula stays valid
///         and no bilevel postsolve is needed.
///
///         WHAT IS LEFT HERE: leader-row bound tightening, and only because
///         its output is an INPUT to the follower certificates of ll_presolve
///         (tighter leader boxes narrow the follower RHS b - Cx).  The leader
///         has no inner optimization to exploit, so every other leader-side
///         reduction is a single-level one and belongs to Presolver on the KKT
///         model -- including the dominated-column fixing of leader columns
///         decoupled from the follower, which is
///         Presolver::complDualFixExempt (bilevel_presolve_compl_dual_fixing).
// -----------------------------------------------------------------------------

#ifndef BEERS_UL_PRESOLVE_H
#define BEERS_UL_PRESOLVE_H 1

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include <beers/util/feature_controls.h>
#include <beers/util/env_flag.hpp>
#include <beers/data/model_ops.h>
#include <beers/data/instance_data.h>

namespace beers
{
  namespace core
  {

    class ULPresolve
    {
    public:
      using Real         = double;
      using Index        = int;
      using Count        = int;
      using InstanceData = beers::util::InstanceData;

      struct UL_Presolve_Stats
      {
        int fbbt_tightened = 0;  //< leader bounds tightened by leader-row FBBT
        int fbbt_fixed     = 0;  //< leader vars driven to a point by FBBT
        int fbbt_rounds    = 0;  //< FBBT fixpoint rounds that tightened anything
        double secs        = 0.0; //< wall time of the whole UL presolve
        bool fired() const
        { return fbbt_tightened != 0; }
      };

    public:
      // Data-level presolve. Must run BEFORE ModelBuilder::hpr and BEFORE
      // ll_presolve, so its tightened leader boxes feed the follower
      // certificates.  Off (bilevel_presolve_upper_level) leaves the data
      // untouched.  integer_leaders: the KKT model keeps the integrality of
      // the integer leader columns (mip-lp), so their tightened bounds are
      // rounded; under lp-lp they are continuous and are not.
      void
      run(InstanceData& data, const util::FeatureControlFields& features = {},
          bool integer_leaders = false);

      const UL_Presolve_Stats& stats() const { return stats_; }

      void
      print_report() const;

    private:
      // Feasibility-based bound tightening (FBBT) on the leader rows
      // (A x + B y {sense} a), tightening LEADER variable boxes only. This
      // includes C-coupled leader vars, whose tighter boxes narrow the follower
      // RHS b - Cx and so feed ll_presolve's follower certificates.
      //
      // SOUNDNESS / REGIME. A leader box tightened by leader-row FBBT still
      // contains every leader-feasible x (FBBT only removes x-values that no
      // (x,y) in the boxes can make leader-feasible), so it is a valid leader
      // box for ll_presolve. Follower boxes are read as inputs but NEVER
      // written: a follower box tightened via leader rows would hold only at
      // leader-feasible points, not over the whole follower polytope, and would
      // corrupt follower-optimality certificates (the regime rule).
      //
      // INTEGER LEADERS. With integer_leaders an integer leader column gets
      // ceil(lb - tol) / floor(ub + tol): Presolver's coefficient
      // strengthening is valid only for integral bounds, and a
      // box such as [2/11, 1] is the point 1.
      //
      // CROSSING BOXES.  If no value of a box satisfies a row, the box is left
      // as it is.  Presolver has the same row and boxes and decides, with its
      // tolerance, whether the instance is infeasible.  Clamping the box
      // instead can put the column outside its bounds: the violated row then
      // looks satisfied, and an infeasible instance gets a solution.  A point
      // inside the box is no better: where the two bounds of an equation cross
      // by round-off, it can leave the row further off than the LP allows, and
      // a feasible instance becomes infeasible.
      void
      fbbt_leader_boxes(InstanceData& data);

      UL_Presolve_Stats stats_;
      bool integer_leaders_ = false;  //< integer_leaders of the last run
      bool enabled_ = true;  //< bilevel_presolve_upper_level of the last run
    };

  } // namespace core
} // namespace beers

#endif // BEERS_UL_PRESOLVE_H
