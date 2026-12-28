// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  C1.a, joint duality fixing: the follower variables that sit at
///         their best value at every follower optimum, for every leader point
///         (proof and design: docs/ll_presolve_spec.md, section C1.a).
///
///         The follower maximizes dl^T y over its '<=' and '=' rows and its
///         bounds.  For y_j with dl_j != 0 let u_j(x) be its bound in the
///         improving direction, or the value at which a row whose only free
///         follower variable is y_j is tight, whichever is reached first.  A
///         set J of such variables is fixed at u_J(x) when, for every leader
///         point in the leader box and every follower-feasible y, the
///         exchanged point (u_J(x), y_K) satisfies every row side that an
///         entry of J can push towards violation.
///
///         Every comparison is decided exactly (lp::ExactSum) on the stored
///         doubles: the rule has no feasibility tolerance.
// -----------------------------------------------------------------------------

#ifndef BEERS_JOINT_FIXING_H
#define BEERS_JOINT_FIXING_H 1

#include <vector>

namespace beers
{
  namespace core
  {

    /// One follower row  sum_p val[p] * v[idx[p]]  {<=, =}  rhs  over the
    /// global variable indices (leader columns first).
    struct LLRow
    {
      std::vector<int>    idx;
      std::vector<double> val;
      double              rhs = 0.0;
      bool                eq  = false;
    };

    struct JointFixingInput
    {
      const std::vector<LLRow>&  rows;
      const std::vector<double>& lb;    //< per variable, +-kHighsInf if absent
      const std::vector<double>& ub;
      const std::vector<double>& dl;    //< follower objective, MAXIMIZED
      int                        n_leader;
      double                     obj_eps;     //< |dl_j| <= obj_eps is a tie
      long                       work_limit;  //< row entries visited
    };

    struct JointFixing
    {
      struct Pin
      {
        int  col;       //< the follower variable
        int  row;       //< the row that gives u_j(x), or -1: a bound does
        bool at_upper;  //< the improving direction is up
      };
      std::vector<Pin> pins;  //< by ascending col
      long work      = 0;
      bool cut_short = false;  //< the work limit ended the search early
    };

    JointFixing joint_duality_fixing(const JointFixingInput& in);

  } // namespace core
} // namespace beers

#endif // BEERS_JOINT_FIXING_H
