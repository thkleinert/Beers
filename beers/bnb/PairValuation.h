/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/PairValuation.h
 * @brief The complementarity pairs of a model valued at a column point, and
 * the row-wise matrix view the row pairs' activities are summed over.
 *
 * Both types are views: they hold pointers to data owned elsewhere
 * (BranchAndBoundData's current model and its row-wise matrix ARstart_,
 * ARindex_, ARvalue_; BranchAndBoundData::pairValuation hands them out) and
 * are cheap to copy.  A view is valid while the data it points to is not
 * rebuilt (runSetup builds the row-wise matrix, a restart rebuilds it).
 */
#ifndef BEERS_BNB_PAIR_VALUATION_H_
#define BEERS_BNB_PAIR_VALUATION_H_

#include <vector>

#include "beers/bnb/ComplementarityPairValue.h"
#include "beers/lp_data/HighsLp.h"
#include "util/HighsInt.h"

class VariableDomain;

namespace beers {
namespace bnb {

// A row-wise copy of a constraint matrix: row r has the entries
// [start[r], start[r + 1]) of index and value.
struct RowwiseMatrixView {
  const std::vector<HighsInt>& start;
  const std::vector<HighsInt>& index;
  const std::vector<double>& value;

  void getRow(HighsInt row, HighsInt& rowlen, const HighsInt*& rowinds,
              const double*& rowvals) const {
    HighsInt rowstart = start[row];
    rowlen = start[row + 1] - rowstart;
    rowinds = index.data() + rowstart;
    rowvals = value.data() + rowstart;
  }
};

// The complementarity pairs of `model` (its bilevel_.pairs, then its
// bilevel_.row_pairs) valued at a column point; read by branching, cuts,
// restarts, the root heuristics, the lambda clean-up and the lambda probe.
class PairValuation {
 public:
  PairValuation(const HighsLp& model, const RowwiseMatrixView& rows)
      : model_(&model), rows_(rows) {}

  // Flat index space over the complementarity pairs: [0, pairs.size()) are
  // the column pairs, the rest are the row pairs.  Callers that need to
  // score or branch on individual pairs iterate this; callers that only need
  // a verdict use BranchAndBoundData::complementarityFeasible.
  HighsInt numPairs() const {
    return static_cast<HighsInt>(model_->bilevel_.pairs.size() +
                                 model_->bilevel_.row_pairs.size());
  }

  // One pair evaluated at `colvalue`.  `clampdom`, when given, first clamps
  // every value read out of `colvalue` into that domain's column bounds, and
  // the row activity into its row bounds.  This is the complementarity
  // analogue of what stock HiGHS does to the integer branching point at
  // `LpRelaxation.cpp:2043` ("for the fractionality we assume that LP
  // bounds are not violated"): a node LP with Status::kUnscaledDualFeasible
  // returns a point that violates the node's own bounds, and measuring a
  // disjunction on such a point reports violations that no feasible point of
  // the node has.  Pass the local domain from a BRANCHING context, where the
  // question is "what is still open HERE".  Never pass one when certifying a
  // candidate incumbent: `addIncumbent` and the leaf test must see the true
  // violation, and a clamp would hide it.
  //
  // The residual and the branching bound stay measured against the MODEL row
  // bounds even when clamping, because the child has to make the ORIGINAL
  // constraint active; a node-locally tightened row bound is not a value at
  // which the model row binds.  With the clamp in place, a violated pair
  // provably yields a strictly tightening child (for a row pair,
  // residual > feastol forces the model bound past the local one on the
  // other side; for a column pair, |value| > feastol forces col_upper > 0),
  // which is the same argument that makes integer branching safe on a bad
  // point.
  ComplementarityPairValue value(HighsInt index,
                                 const std::vector<double>& colvalue,
                                 const VariableDomain* clampdom = nullptr,
                                 const double* row_activity = nullptr) const;
  // The row-pair activity sum of value() (before the row clamp):
  // sum_k a_k * colVal(col_k) in row order.  `row_activity` above passes a
  // value computed by this function for the same (row, colvalue, clampdom),
  // e.g. cached because no input of the sum changed
  // (BEERS_LAMBDA_CLEANUP_PV_INCR); the result is then bitwise the same.
  double rowActivity(HighsInt row, const std::vector<double>& colvalue,
                     const VariableDomain* clampdom) const;

  const HighsLp& model() const { return *model_; }
  const RowwiseMatrixView& rows() const { return rows_; }

 private:
  const HighsLp* model_;
  RowwiseMatrixView rows_;
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_PAIR_VALUATION_H_
