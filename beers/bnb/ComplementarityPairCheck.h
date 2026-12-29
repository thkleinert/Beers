// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/bnb/ComplementarityPairCheck.h
 * @brief The tolerance test of one complementarity pair in the original
 * space, shared by the feasibility checks of the MIP solver and its data.
 */
#ifndef BEERS_BNB_COMPLEMENTARITY_PAIR_CHECK_H_
#define BEERS_BNB_COMPLEMENTARITY_PAIR_CHECK_H_

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace beers {
namespace bnb {

// A pair's primal side: the residual of the column value or row activity
// `value` from the pair's reference bound `bound` on its at_upper side (see
// ComplementarityPair / ComplementarityRowPair).
inline double complPairResidual(bool at_upper, double bound, double value) {
  return at_upper ? bound - value : value - bound;
}

// The plain measure of a pair: min(|primal|, |dual|), with `primal` the
// residual of complPairResidual.
inline double complMinViolation(double primal, double dual) {
  return std::min(std::fabs(primal), std::fabs(dual));
}

// ORIGINAL-SPACE complementarity pair judgement.  A pair's residual side is
// "zero" when `value` (a column value, or a row activity from
// calculateRowValuesQuad) lies within `tol` of the pair's reference bound
// `bound`.  That is tested in exactly the rounded form of the bound tests in
// BranchAndBound::solutionFeasible (`value < lower - tol`, `value > upper +
// tol`), NOT as fabs(bound - value) <= tol: where ulp(bound) exceeds tol
// (|bound| ~ 1e10 with tol = 1e-6) `bound - tol` rounds to bound - 1 ulp, so
// the bound form accepts a 1-ulp miss that the residual form rejects -- and a
// row-bound test and a row-pair test with the same tol then disagree on the
// same point.  The test is symmetric in the side, so a pair's at_upper flag
// does not enter it.  It is weakly more permissive than the residual form:
// wherever the residual form accepts, so does this one.
inline bool complResidualWithinTol(double value, double bound, double tol) {
  return !(value < bound - tol) && !(value > bound + tol);
}

// Violation of one ORIGINAL-space pair: min(|residual|, |dual|), where the
// residual is measured from the pair's reference bound on its at_upper side.
// A pair whose residual side passes complResidualWithinTol reports at most
// `tol`, so `violation <= tol` is the verdict "residual side within tol (bound
// form) OR |dual| <= tol".  Values the residual form already accepted are
// reported unchanged.
//
// `weight` is a row pair's dual_weight: the dual is zero when |dual| * weight
// is within `tol`.  A dual that is within `tol` only without the weight still
// passes where residual * dual, the pair's share of the follower's optimality
// gap, is at most `tol`: next to coefficients of 1e10 the activity of a tight
// row is rounded by more than `tol`.
inline double complPairViolation(double value, double bound, bool at_upper,
                                 double dual, double tol,
                                 double weight = 1.0) {
  const double resid = complPairResidual(at_upper, bound, value);
  const double viol = complMinViolation(resid, dual * weight);
  if (viol > tol && complResidualWithinTol(value, bound, tol)) return tol;
  if (viol > tol && std::fabs(dual) <= tol && resid * dual <= tol)
    return std::fabs(dual);
  return viol;
}

// The verdicts on one pair.  Each answers a different question, and the
// callers rely on the difference.
//
// The pair is violated in the plain measure: min(|primal|, |dual|) > tol.
// The verdict of the presolved-space acceptance gate (complementarityVerdict).
inline bool complMinViolated(double primal, double dual, double tol) {
  return complMinViolation(primal, dual) > tol;
}

// The pair is violated in the bound form: complPairViolation > tol.  The
// verdict of the incumbent gate (solutionFeasible) and of the final
// original-space check (verifyComplementarityInOriginalSpace).
inline bool complPairViolated(double value, double bound, bool at_upper,
                              double dual, double tol, double weight = 1.0) {
  return complPairViolation(value, bound, at_upper, dual, tol, weight) > tol;
}

// The pair can be branched on after the original-space check rejected a
// leaf (originalSpaceViolatedPairs): it is violated in the bound form, or its
// dual is below -tol.  The second clause names pairs that
// complPairViolated alone does not name, so this verdict is not the
// incumbent gate's.
inline bool complPairBranchable(double value, double bound, bool at_upper,
                                double dual, double tol, double weight = 1.0) {
  return complPairViolated(value, bound, at_upper, dual, tol, weight) ||
         dual < -tol;
}

// Both sides of the pair are positive beyond tol: residual > tol and
// dual > tol.  The separation trigger on an LP solution
// (hasViolatedComplementarityPair) and the pairs the complementarity cuts
// separate (ComplementarityCuts::collectViolatedPairs), signed, so a side
// on the wrong side of zero does not count.
inline bool complBothSidesPositive(double residual, double dual, double tol) {
  return residual > tol && dual > tol;
}

// Where a pair is judged at a point of the ORIGINAL model.  `pair` supplies
// bound_val and at_upper (null: the pair is skipped); `value` indexes the
// column values (column pair) or the row activities (row pair); `dual`
// indexes the column values.
template <class Pair>
struct OriginalPairSite {
  const Pair* pair = nullptr;
  std::ptrdiff_t value = -1;
  std::ptrdiff_t dual = -1;
};

// The walk over complementarity pairs at a point of the ORIGINAL model:
// `x` the original column values, `ax` the original row activities.  The
// caller maps and guards each pair: locate_col(i) and locate_row(k) return
// an OriginalPairSite for column pair i and row pair k.  For every located
// pair, in order, column pairs first, visit(is_row, index, value, bound,
// at_upper, dual, weight) receives the pair's value (x[site.value] or
// ax[site.value]), the judging pair's bound_val and at_upper, and
// x[site.dual], and the dual's weight (1 for a column pair).  The caller judges
// the pair with its own verdict.
template <class LocateCol, class LocateRow, class Visit>
void forEachOriginalSpacePair(std::size_t num_col_pairs,
                              std::size_t num_row_pairs, const double* x,
                              const double* ax, LocateCol locate_col,
                              LocateRow locate_row, Visit visit) {
  for (std::size_t i = 0; i < num_col_pairs; ++i) {
    const auto site = locate_col(i);
    if (!site.pair) continue;
    visit(false, i, x[site.value], site.pair->bound_val, site.pair->at_upper,
          x[site.dual], 1.0);
  }
  for (std::size_t k = 0; k < num_row_pairs; ++k) {
    const auto site = locate_row(k);
    if (!site.pair) continue;
    visit(true, k, ax[site.value], site.pair->bound_val, site.pair->at_upper,
          x[site.dual], site.pair->dual_weight);
  }
}

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_COMPLEMENTARITY_PAIR_CHECK_H_
