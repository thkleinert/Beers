// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  General instance data struct for a linear bilevel problem.
// -----------------------------------------------------------------------------

#ifndef UTIL_INSTANCE_DATA_H
#define UTIL_INSTANCE_DATA_H 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <array>
#include <string>
#include <vector>

#include <beers/data/sparse_matrix.hpp>
#include <beers/data/sparse_vector.hpp>
#include <beers/data/variable_vector.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace beers
{
  namespace util
  {

    /// The refusal of a quadratic objective: Beers solves linear bilevel
    /// problems, and the instance loader and the PADM blocks stop with
    /// this message on a quadratic objective.  InstanceData has no
    /// quadratic blocks, so instance data built in memory is linear.
    constexpr const char* kQuadraticObjectiveRefusal =
      "the instance has a quadratic objective, and Beers solves linear "
      "bilevel problems only";

    /**
     * @brief  Instance data struct for linear bilevel problems.
     *         It holds all data for problems of the form:
     *         min  c_u^T x + d_u^T y
     *         s.t. Ax + By >= a
     *              min  c_l^T x + d_l^T y
     *              s.t. Cx + Dy <= b
     *
     */
        class InstanceData
    {
      /** @name  Type definitions. */
      //@{
      using Real      = double;
      using Dimension = int;
      using Count     = int;
      using Index     = Dimension;

      using IndexVector = std::vector<Index>;
      using RealVector  = std::vector<Real>;
      using CharVector  = std::vector<char>;

      using SparseMatrix   = beers::util::SparseMatrix;
      using SparseVector   = beers::util::SparseVector;
      using VariableVector = beers::util::VariableVector;
      //@}

    public:

      /** @name:  Matrices, vectors and sizes, that are needed in any case. */
      //@{
      /// upper level objective
      SparseVector cu;
      SparseVector du;
      // Leader objective CONSTANT (HighsLp::offset_ of the .mps, already
      // multiplied by the leader's sense the same way cu/du are).  The MPS
      // objective row's RHS entry lands here; dropping it shifts the reported
      // optimum by exactly this value.  The follower has no constant: the .aux
      // file carries coefficients only.
      Real ul_obj_const = Real(0);
      /// upper level constraints
      SparseMatrix A;
      SparseMatrix B;
      SparseVector a;
      /// lower level objective
      SparseVector cl;
      SparseVector dl;
      /// The follower objective's sense in the instance file (+1 minimize,
      /// -1 maximize); dl is stored in MAXIMIZE convention, dl = -sense * c.
      int ll_obj_sense = 1;
      /// lower level constraints
      SparseMatrix C;
      SparseMatrix D;
      SparseVector b;
      /// other stuff regarding constraints and variables
      CharVector constraint_sense; //< this holds all constraint senses
      VariableVector primal_vars;  //< this holds variable bounds etc.
      /// some problem sizes
      //
      // NB: every scalar below carries an in-class initialiser -- this
      // class has no constructor and the loader fills a stack-allocated
      // instance partly by ACCUMULATION (`+= 1`), so an uninitialised
      // counter would be indeterminate.  (full story: docs/internal/misc.md)
      Dimension num_primal_vars = 0;
      Dimension ul_num_primal_vars = 0;
      Dimension ll_num_primal_vars = 0;
      Dimension num_primal_constraints = 0;
      Dimension ul_num_primal_constraints = 0;
      Dimension ll_num_primal_constraints = 0;
      /// some vectors for convenience to track bounds
      IndexVector linking_vars_idxs;
      IndexVector ll_var_with_lb_idxs;
      IndexVector ll_var_with_ub_idxs;
      /// some more characteristic values;
      Dimension ul_num_integer_vars = 0;
      Dimension ul_num_binary_vars = 0;
      Dimension ll_num_integer_vars = 0;
      Dimension ll_num_binary_vars = 0;
      //@}


      /** @name: Accessor functions for optional convenience sizes, vectors etc. */
      //@{
      Dimension ll_num_var_with_lb = 0;
      Dimension ll_num_var_with_ub = 0;
      Dimension num_linking_variables = 0;

      /// The lower-level DUAL-BLOCK LAYOUT, shared by every consumer (the
      /// KKT model's dual columns, PADM's 2nd model, greedy's dual
      /// packaging, ll_presolve's scratch vectors, solution splitting):
      ///
      ///   [ row duals lambda_r            (ll_num_primal_constraints)
      ///   | lb-bound duals mu_lb          (ll_var_with_lb_idxs order)
      ///   | ub-bound duals mu_ub          (ll_var_with_ub_idxs order) ]
      ///
      /// These accessors are the ONE place that layout is written down;
      /// they return BLOCK-RELATIVE positions (add the consumer's base,
      /// e.g. first_dual_var_idx, for absolute column indices).  `pos` is
      /// the position inside ll_var_with_lb_idxs / ll_var_with_ub_idxs,
      /// NOT a variable index.
      Dimension num_ll_duals() const
      {
        return ll_num_primal_constraints + ll_num_var_with_lb +
               ll_num_var_with_ub;
      }
      Dimension lb_dual_pos(Dimension pos) const
      {
        return ll_num_primal_constraints + pos;
      }
      Dimension ub_dual_pos(Dimension pos) const
      {
        return ll_num_primal_constraints + ll_num_var_with_lb + pos;
      }
      //@}


      /**
       *  @brief  Pre-solve structure report: leader<->follower coupling stats
       *          and an implied-binary interdiction detector.
       *
       *  With UL constraints A x + B y >= a and LL constraints C x + D y <= b
       *  (x = leader, y = follower), B = follower vars in UL constraints and
       *  C = leader vars in LL constraints -- the two coupling directions.
       *
       *  Implied-binary: under the zero-sum certificate conditions (B empty,
       *  C present, LL objective leader-free, du a positive multiple of dl)
       *  plus an integral leader polytope, the leader optimum sits at an
       *  integral vertex -- a continuous (-r lp-lp) leader is binary at
       *  optimum and the instance is a binary interdiction.
       *  (concavity derivation: docs/internal/misc.md)
       */
      /**
       *  @brief  Zero-sum ("implied-binary") interdiction certificate: leader
       *          enters the follower only via the RHS (C present, B empty),
       *          the LL objective has no leader term, and the leader
       *          objective on the follower (du) is a positive multiple of
       *          the follower objective (dl) -- see report_structure()'s
       *          docstring for the full derivation. Factored out of
       *          report_structure() (which only printed it) so it can also
       *          gate the implied binarity of the linking leader columns
       *          (sd_exact::linking_binarity, bilevel_sd_exact_row): a
       *          binary optimum exists only when the leader's
       *          own objective actually correlates with minimizing the
       *          follower's value, which is exactly this certificate --
       *          the inter-fire structural fingerprint alone (LL rows only)
       *          says nothing about the leader's objective and does not
       *          imply it.
       */
      struct ZeroSumCertificate
      {
        bool ul_pure_leader   = false;
        bool has_coupling     = false;
        bool ll_obj_no_leader = false;
        bool zero_sum         = false;
        bool ok               = false;  // AND of the four conditions above
        // The proportionality constant in du = ratio * dl, i.e.
        // leader objective = ratio * phi(y) on the follower columns. Only
        // meaningful when zero_sum; consumers that need to convert a LEADER
        // objective value back into a follower value phi must divide by it.
        Real ratio            = Real(0);
      };

      ZeroSumCertificate
      zero_sum_interdiction_certificate() const;

      // ul_relaxed / ll_relaxed: whether that level's integrality is dropped in
      // the single-level reformulation actually solved (LP-LP relaxes both;
      // MIP-LP keeps the upper level integer, relaxes the lower level).
      // budget_polytope_integral: whether the CALLER separately confirmed the
      // leader's own budget row has the box+cardinality shape needed for the
      // "leader optimum is at an integral vertex" claim below (this class
      // only checks the zero-sum/coupling condition -- see the comment on
      // that print for why the two are different and both required).
      void
      report_dimensions(bool ul_relaxed, bool ll_relaxed) const;

      void
      report_structure(bool ul_relaxed, bool ll_relaxed,
                        bool budget_polytope_integral = false) const;

      /**
       *  @brief  The place in the original data where an error the
       *          feasibility tolerance allows does the most harm.
       *
       *  A row with the largest coefficient a_j and another coefficient a_k:
       *  an error e in column j, or in the row itself, can move column k by
       *  e * max(1, |a_j|) / |a_k|.  `movement` is that factor, and
       *  `amplification` the same in units of a movement that counts: 1, or
       *  1e-4 of column k's range where that is more, so that a big-M which is
       *  the real size of column k (x <= M z, x up to M) does not qualify.
       *  The range is what the declared boxes and three passes over the rows
       *  leave.
       *
       *  A term worth no more than the tolerance over its column's range is
       *  mostly round-off and left out, but only where a larger term of the
       *  row can take up such an error.  An integer column with an integral
       *  coefficient cannot: eps * y <= x with binary x ties y to x however
       *  small eps * y is.
       *
       *  A follower objective coefficient d_k is the right-hand side of a
       *  stationarity row of the single-level model, which holds within the
       *  same error, so it counts as 1 / |d_k|.  Fixed columns are left out.
       */
      struct CoefficientRisk
      {
        /// The worst entry at one tolerance.
        struct Entry
        {
          Real amplification = Real(0);
          /// Movement of column k per unit of error.
          Real movement = Real(0);
          /// The entry is a follower objective coefficient (no row, no j).
          bool follower_cost = false;
          std::string row;
          /// Column j, the one of the row's largest coefficient.
          std::string large_col;
          Real large_coef = Real(0);
          /// Column k, whether it is declared integer, and its declared box.
          std::string small_col;
          Real small_coef = Real(0);
          bool small_integer = false;
          Real small_width = Real(0);

          /// A coefficient of the file so small (1e-9 or less) that it is
          /// ignored although it matters: it can be worth
          /// `ignored_activity`, more than the tolerance, in its row, or it
          /// is worth less and ties its column to the row all the same (no
          /// larger term can take up an error; `ignored_untied`).  Zero
          /// where there is none.
          /// `ignored_effect` is the movement of a column that follows, in
          /// the units of tolerance * amplification.
          Real ignored_activity = Real(0);
          Real ignored_effect = Real(0);
          std::string ignored_row;
          std::string ignored_col;
          Real ignored_coef = Real(0);
          bool ignored_integer = false;
          bool ignored_untied = false;
        };

        /// The tolerances 1e-10 (the least the option takes) to 1e-3.
        static constexpr int kNumTolerances = 8;
        static Real tolerance_of(int idx);
        /// The worst entry at each of them, with the names of the instance.
        /// The loader fills them in.
        std::array<Entry, kNumTolerances> entries;
        /// The one at the power of ten nearest to `tolerance`.
        const Entry& at(Real tolerance) const;

        /// The warning for a solve at this feasibility tolerance, two lines
        /// and an empty one.  It is on the amplified error where tolerance *
        /// amplification is at least 0.99, that is where an allowed error
        /// moves a column by an amount that counts; on the ignored
        /// coefficient where there is no such error or `ignored_effect`
        /// counts as well; empty otherwise.
        std::string warning(Real tolerance) const;
        /// The largest power of ten below `tolerance`, down to 1e-9, at which
        /// the worst entry at that tolerance moves a column by at most a
        /// tenth of what counts; 1e-9 if there is none, 0 if `tolerance` is
        /// 1e-9 or less.  At 1e-9 the LPs' dual tolerance, a tenth of it, is
        /// the least their option takes.
        Real offered(Real tolerance) const;
      };
      CoefficientRisk coefficient_risk;

    }; // class InstanceData

  } // namespace util
} // namespace beers
#endif // UTIL_INSTANCE_DATA_H

// Local Variables:
// mode:C++
// End:
