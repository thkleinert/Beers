// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  C1.f, block bases: the follower blocks that have one optimal dual
///         vector for every leader point (proof and design:
///         docs/ll_presolve_spec.md, section C1.f).
///
///         The follower maximizes dl^T y over its '<=' and '=' rows and its
///         bounds.  A block is a connected component of follower rows and
///         follower variables, connected through follower columns.  An optimal
///         basis of the block at one leader point is dual feasible at every
///         leader point.  Where its primal solution, which is affine in x,
///         satisfies all rows and bounds of the block at every x of the
///         leader box at which the block is feasible, its dual vector lambda*
///         is optimal at all of them, and the follower-optimal points of the
///         block are the feasible points complementary to lambda*.
///
///         An LP proposes the basis.  Everything else is decided from the
///         stored doubles in outward-rounded arithmetic (basis_enclosure.h).
///         What rounding leaves open is refused, and so is a multiplier that
///         the KKT model's tolerance cannot tell from zero.
// -----------------------------------------------------------------------------

#ifndef BEERS_BLOCK_BASIS_H
#define BEERS_BLOCK_BASIS_H 1

#include <chrono>
#include <vector>

#include <beers/core/joint_fixing.h>
#include <beers/util/feature_controls.h>

namespace beers
{
  namespace core
  {

    struct BlockBasisInput
    {
      const std::vector<LLRow>&  rows;  //< all follower rows, current senses
      /// Per variable, +-kHighsInf if absent: the KKT model's box for the
      /// leader columns, the follower's own bounds for the others.
      const std::vector<double>& lb;
      const std::vector<double>& ub;
      const std::vector<double>& dl;    //< follower objective, MAXIMIZED
      /// Follower variables that are constants here (at lb == ub in this
      /// input): they do not connect rows and get no decision.
      const std::vector<char>&   constant;
      int                        n_leader;
      double                     obj_eps;       //< a block with only
                                                //  |dl_j| <= obj_eps, or with
                                                //  costs that equations give,
                                                //  is skipped
      long                       work_limit;    //< about entries visited, all blocks
      int                        threads;
      /// Looked at between blocks.
      std::chrono::steady_clock::time_point deadline;
      const util::FeatureControlFields& controls;
    };

    struct BlockBasis
    {
      /// What lambda* says about a row or about a follower variable's bounds.
      enum class Side : char
      {
        kNone,   //< not in a certified block, or an equation: no statement
        kZero,   //< the multiplier (both bound multipliers) is zero
        kUpper,  //< positive: the row is tight / the variable at its upper bound
        kLower   //< positive: the variable is at its lower bound
      };
      struct Block { std::vector<int> rows, cols; };
      std::vector<Side>   row;     //< per follower row
      std::vector<Side>   col;     //< per variable
      /// Per follower row, a value not below lambda*, 0 outside the blocks.
      std::vector<double> lambda_ub;
      /// The certified bases: 'B' basic, 'N' a row at its right-hand side,
      /// 'L'/'U'/'F' a variable at its lower bound, upper bound, or at 0.
      std::vector<char>   row_status, col_status;
      std::vector<Block>  blocks;  //< the certified blocks

      // Census of the blocks with a cost that the follower can change.
      int  n_blocks         = 0;
      int  n_no_restriction = 0;  //< every feasible y is optimal: left alone
      int  n_not_affine     = 0;  //< the basis solution leaves the block, or
                                //  the LP took too many iterations
      int  n_unproven       = 0;  //< a sign that is open or within tolerance
      int  n_no_basis       = 0;  //< no follower optimum at the leader point
      int  n_out_of_work    = 0;
      int  n_certified_cols = 0;
      long work             = 0;
    };

    BlockBasis block_bases(const BlockBasisInput& in);

  } // namespace core
} // namespace beers

#endif // BEERS_BLOCK_BASIS_H
