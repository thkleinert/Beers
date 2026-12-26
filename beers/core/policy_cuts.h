// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Follower-policy root cuts: linear minorants of the follower value
///         function from affine follower rules, for any instance with a
///         continuous linear follower.  They stand in for the strong-duality
///         root block where that block is vacuous.
///
///         An affine rule yhat(x) = y0 + Y x that satisfies every follower
///         row and every follower bound for all points (x, y') of the
///         high-point relaxation (HPR) is one feasible follower response per
///         leader decision.  The follower's optimum is at least as good, so
///         in the stored MAXIMIZE convention of the follower objective dl
///
///             dl'y - (dl'Y) x >= dl'y0
///
///         holds at every bilevel-feasible point: a row over the original
///         (x, y) columns.
// -----------------------------------------------------------------------------

#ifndef BEERS_POLICY_CUTS_H
#define BEERS_POLICY_CUTS_H 1

#include <vector>

#include <beers/data/instance_data.h>
#include <beers/data/model_ops.h>
#include <beers/util/feature_controls.h>

namespace beers
{
  namespace core
  {
    namespace policy_cuts
    {
      using InstanceData = beers::util::InstanceData;

      // Size gates of the step (constants, not controls): the rule has one
      // unknown per follower variable plus one per pattern entry (a
      // follower variable and a leader variable that share a follower row).
      constexpr int kMaxRuleUnknowns = 20000;
      constexpr int kMaxHprDimension = 20000;   // columns, and rows

      // A cut  sum value*col >= lower  over the original (x, y) columns.
      using Row = HighsLp::BilevelAnnotations::OriginalSpaceRow;

      // What one search did, for the log and the work account.
      struct Outcome
      {
        int cuts = 0;
        // LP work in LP work units (the auxiliary clock of the step's LPs
        // plus its own scans and row building at the clock's rates).
        double work = 0.0;
      };

      // -----------------------------------------------------------------
      // Kelley loop.  `hpr` is a fresh HPR model (integrality relaxed),
      // loaded into the loop's master LP.  Each round solves the master,
      // the follower LP at the master's leader point, and -- when the
      // master's follower point is worse than the follower optimum -- the
      // rule LP whose rule gives the tightest cut at the master point.
      // A cut is taken only from a rule proven feasible on the whole HPR
      // polyhedron, by constraint generation: the rule LP holds the rule
      // constraints at sampled HPR points, and a check sweep that finds no
      // violated HPR vertex (to the LP feasibility tolerance) proves the
      // rule.  Every cut is added to the master and appended to `rows`
      // (over the HPR's columns, the first columns of the B&B model).
      //
      // All LPs are auxiliary LPs on the LP interface (`threads` as
      // configured; with the node-LP engine selected in `controls` its
      // auxiliary route answers them).  The first rule search gives up
      // after one effort second of work without a proven rule.  Under work budgets
      // `time_cap` bounds the whole step in effort seconds and `wall_cap`,
      // the wall time left of the solve, is its only wall stop; in wall
      // mode `time_cap` is wall seconds.  Prints the step's log row.
      // -----------------------------------------------------------------
      Outcome
      find_root_cuts(const HighsLp& hpr,
                     const InstanceData& data,
                     const util::FeatureControlFields& controls,
                     double time_cap, int threads, double wall_cap,
                     std::vector<Row>& rows);

    } // namespace policy_cuts
  } // namespace core
} // namespace beers

#endif // BEERS_POLICY_CUTS_H
