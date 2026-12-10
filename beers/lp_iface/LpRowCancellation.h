/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpRowCancellation.h
 * @brief Cancellation of a dense row against an equation it contains.
 *
 * A dense row r that agrees with a multiple s of an equation e on the
 * equation's support is replaced by r - s e, which removes the entries the
 * multiple cancels exactly.  The LPs are the same LP: the same feasible
 * set, the same objective, the same basis (r - s e differs from r by the
 * constant s rhs_e on every point that satisfies e), and the duals map
 * back by y_e = y'_e - s y'_r (the other duals, the reduced costs and the
 * column values are unchanged).
 *
 * The strong-duality root block's corner row is such a row on models whose
 * follower objective is a multiple of an equation of the model
 * (core2536-691_0_100: objective = 128 times the budget equation): the
 * dense row then holds the equation's information at a magnitude of
 * 1e10, and the remainder that decides it (coefficients of 1e-6) lies
 * below the primal tolerance's resolution there.  The dual simplex meets
 * that row as total dual degeneracy and as near-singular bases of columns
 * parallel to 1e-8; after the cancellation the row holds the remainder
 * alone, with right-hand side 0.
 */
#ifndef LP_IFACE_LP_ROW_CANCELLATION_H_
#define LP_IFACE_LP_ROW_CANCELLATION_H_

#include <vector>

#include "beers/lp_iface/LpSolverTypes.h"

// Row r of the cancelled LP is row r of the given LP minus scale times
// equation e.
struct LpRowCancellation {
  LpIndex row = -1;
  LpIndex equation = -1;
  double scale = 0.0;
};

// The entries above which a row of an LP with `num_col` columns is dense:
// max(0.3 num_col, 200), the engine's dense-row rule.
double lpDenseRowEntries(LpIndex num_col);

// Finds the cancellations of `in` and writes the cancelled LP to `out`.
// A row qualifies when it is dense (more than max(0.3 n, 200) entries, the
// engine's dense-row rule) and an equation e of at least two entries
// whose support lies in the row's satisfies: one scale s, |s| <= 1e3, makes
// a_rj - s a_ej exactly 0 on at least 9 of 10 of e's entries, and those
// exact cancellations are at least half of the row's entries.  Among
// several equations the one with the most exact cancellations is taken
// (the lowest index on a tie), one equation per row.  Returns false, and
// leaves `out` and `cancellations` empty, when no row qualifies.
bool cancelDenseRows(const LpModel& in, LpModel& out,
                     std::vector<LpRowCancellation>& cancellations);

// Maps row duals of the cancelled LP back to the given LP.
void restoreRowDuals(const std::vector<LpRowCancellation>& cancellations,
                     std::vector<double>& row_dual);

#endif  // LP_IFACE_LP_ROW_CANCELLATION_H_
