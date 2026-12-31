// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Enclosures of the solutions of M^T z = b for a square sparse matrix
///         M of doubles: Gaussian elimination in outward-rounded interval
///         arithmetic (interval.h).  Success proves that M is regular, and
///         every solution returned holds the exact one.  With entries for
///         which the elimination is exact (such as a triangular or a +-1
///         matrix) the solution is exact.
// -----------------------------------------------------------------------------

#ifndef BEERS_BASIS_ENCLOSURE_H
#define BEERS_BASIS_ENCLOSURE_H 1

#include <utility>
#include <vector>

#include <beers/core/interval.h>

namespace beers
{
  namespace core
  {

    class BasisEnclosure
    {
    public:
      using Entry  = std::pair<int, double>;    //< (row, value)
      using Sparse = std::vector<std::pair<int, Interval>>;

      /// Factorizes the matrix with these columns.  False: no pivot is proven
      /// nonzero, or `work` (entries visited, added to) passed the limit.
      bool factorize(const std::vector<std::vector<Entry>>& columns,
                     long& work, long work_limit);

      /// The nonzeros of z with M^T z = b; b is indexed by column and may
      /// repeat an index, z by row.
      const Sparse& solve_transposed(const Sparse& b, long& work);

    private:
      using Row = std::vector<std::pair<int, Interval>>;
      struct Step
      {
        int      row, col;
        Interval pivot;
        Row      others;   //< the pivot row's other entries, by column
      };
      std::vector<Step> steps_;
      std::vector<int>  step_of_row_, step_of_col_;
      /// Per row k: (step t, f) where step t subtracted f times its row from k.
      std::vector<Row>  updates_;
      std::vector<Row>  targets_;   //< the same by step: (row k, f)
      // scratch, by step
      std::vector<Interval> value_;
      std::vector<char>     marked_;
      std::vector<int>      heap_;
      Sparse                result_;
    };

  } // namespace core
} // namespace beers

#endif // BEERS_BASIS_ENCLOSURE_H
