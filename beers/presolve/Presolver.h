// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/presolve/HPresolve.h; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file presolve/Presolver.h
 * @brief
 */
#ifndef BEERS_PRESOLVE_PRESOLVER_H_
#define BEERS_PRESOLVE_PRESOLVER_H_
#include <cassert>
#include <cmath>
#include <cstdint>
#include <list>
#include <map>
#include <queue>
#include <set>
#include <unordered_map>
#include <vector>

#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "beers/lp_data/HighsLp.h"
#include "beers/lp_data/BeersOptions.h"
#include "beers/bnb/BranchAndBound.h"
#include "presolve/HPresolveAnalysis.h"
#include "util/HighsCDouble.h"
#include "util/HighsHash.h"
#include "util/HighsHashTree.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMatrixSlice.h"

#include "beers/presolve/ComplementarityPresolveCounts.h"
#include "beers/presolve/ComplPresolveState.h"

class VariableDomain;

namespace presolve {

class PostsolveStack;

class Presolver {
  // pointer to model and options that where presolved
  HighsLp* model;
  const BeersOptions* options;
  HighsTimer* timer;
  BranchAndBound* mipsolver = nullptr;
  // The postsolve stack of the running presolve (set in run()), used to map
  // a row to its ORIGINAL index when its scaling is recorded for the MIP
  // (BranchAndBoundData::notePresolveRowScale).
  const PostsolveStack* runPostsolveStack = nullptr;
  double primal_feastol;

  // triplet storage
  std::vector<double> Avalue;
  std::vector<HighsInt> Arow;
  std::vector<HighsInt> Acol;

  // linked list links for column based links for each nonzero
  std::vector<HighsInt> colhead;
  std::vector<HighsInt> Anext;
  std::vector<HighsInt> Aprev;

  // splay tree links for row based iteration and nonzero lookup
  std::vector<HighsInt> rowroot;
  std::vector<HighsInt> ARleft;
  std::vector<HighsInt> ARright;

  // length of rows and columns
  std::vector<HighsInt> rowsize;
  std::vector<HighsInt> rowsizeInteger;
  std::vector<HighsInt> rowsizeImplInt;
  std::vector<HighsInt> colsize;

  // vector to store the nonzero positions of a row
  std::vector<HighsInt> rowpositions;

  // stack to reuse free slots
  std::vector<HighsInt> freeslots;

  // vectors holding implied bounds on primal and dual variables as well as
  // their origins
  std::vector<double> implColLower;
  std::vector<double> implColUpper;
  std::vector<HighsInt> colLowerSource;
  std::vector<HighsInt> colUpperSource;
  std::vector<double> rowDualLower;
  std::vector<double> rowDualUpper;
  std::vector<double> implRowDualLower;
  std::vector<double> implRowDualUpper;
  std::vector<HighsInt> rowDualLowerSource;
  std::vector<HighsInt> rowDualUpperSource;
  std::vector<std::set<HighsInt>> colImplSourceByRow;
  std::vector<std::set<HighsInt>> implRowDualSourceByCol;

  // implied bounds on values of primal and dual rows computed from the bounds
  // of primal and dual variables
  HighsLinearSumBounds impliedRowBounds;
  HighsLinearSumBounds impliedDualRowBounds;

  std::vector<HighsInt> changedRowIndices;
  std::vector<uint8_t> changedRowFlag;
  std::vector<HighsInt> changedColIndices;
  std::vector<uint8_t> changedColFlag;

  std::vector<std::pair<HighsInt, HighsInt>> substitutionOpportunities;

  std::unordered_map<HighsInt,
                     HighsHashTree<std::pair<HighsInt, HighsInt>, double>>
      liftingOpportunities;

  // set with the sizes and indices of equation rows sorted by the size and a
  // vector to access there iterator positions in the set by index for quick
  // removal
  std::set<std::pair<HighsInt, HighsInt>> equations;
  std::vector<std::set<std::pair<HighsInt, HighsInt>>::iterator> eqiters;

  // Deferred re-keying of `equations`.  Its key is (row size, row), so every
  // single nonzero removed from an equation row invalidates that row's key
  // and, eagerly, costs a red-black erase + insert.  On a KKT model where
  // presolve removes millions of nonzeros from a handful of dense equation
  // rows this dominates: square47_0_100 does 18.8M re-keys of ~2.3k rows,
  // 12% of the presolve.  Instead the row is queued here and re-keyed once,
  // in flushEquationReinserts().  Only three places ever READ the set
  // (removeDoubletonEquations, removeDependentEquations, sparsify); each is
  // wrapped in an EquationReadScope that flushes on entry and switches
  // reinsertEquation back to the eager path for its duration, so no reader
  // can ever observe a set that differs from the eagerly maintained one --
  // in particular the order in which the readers walk the set, and hence
  // which reductions fire, is unchanged.
  //
  // LOAD-BEARING: the queue defers only an erase+emplace PAIR for one row, so
  // it never changes the set's CARDINALITY.  That is what makes the two
  // unscoped `equations.empty()` tests in okFromCSC/okFromCSR safe.  Deferring
  // a pure insert or a pure erase would break them silently.
  // The key is captured at DEFERRAL time, not recomputed at flush time.  The
  // eager path writes the key at the moment of the size change, while
  // isEquation(row) still holds; recomputing it later would diverge if the
  // row stopped being an equation in between (eager would hold the new key,
  // deferred the old one) -- a differently ordered set, hence a different set
  // of reductions.  No current code path relaxes one side of an equation, but
  // capturing the key costs nothing and removes the dependency on that.
  std::vector<HighsInt> pendingEqReinsert;
  std::vector<uint8_t> eqReinsertPending;
  std::vector<HighsInt> pendingEqKey;
  bool eqDeferActive = true;

  bool shrinkProblemEnabled;
  size_t reductionLimit;

  // Cache of HighsHashHelpers::sparse_index_pow(i) for i = 0, 1, ...: the
  // index factor the row/column hashing in detectParallelRowsAndCols would
  // otherwise re-derive with a modular exponentiation for every nonzero, twice.
  // The entries depend on nothing but the index (row and column indices share
  // the same table), so this is grow-only and never invalidated -- not even by
  // shrinkProblem, which only renumbers indices downwards.
  std::vector<std::uint64_t> sparseIndexPow;

  // vectors storing singleton rows and columns
  std::vector<HighsInt> singletonRows;
  std::vector<HighsInt> singletonColumns;

  // flags to mark rows/columns as deleted
  std::vector<uint8_t> rowDeleted;
  std::vector<uint8_t> colDeleted;

  // flag marking columns that participate in a complementarity pair.  These
  // must not be substituted out or fixed by presolve, otherwise the pair would
  // be lost (or its branchable column eliminated).  Bound tightening on them is
  // still allowed.
  std::vector<uint8_t> colComplMember;
  // Primal members of BOUND-AWARE pairs (at_upper or nonzero bound_val):
  // their pair's reference bound is a snapshot in the column's original
  // units, so pure column scalings -- which origColZeroSetChanged ignores
  // by design -- must not touch them (see okSetInput and scaleMIP).
  std::vector<uint8_t> colBoundPairPrimal;
  // The pairs each column is a member of, for emptyCol: the positions in
  // model->bilevel_.pairs whose first or second is the column, ascending
  // (compressed: the column's entries are [colPairStart[col],
  // colPairStart[col + 1])), and the number of row pairs whose dual is the
  // column.  Built on first use; okSetInput, shrinkProblem and
  // dropResolvedComplementarityPairs drop it, since they renumber, reorder
  // or shorten the pair lists.
  std::vector<HighsInt> colPairStart;
  std::vector<HighsInt> colPairIndex;
  std::vector<HighsInt> colRowPairCount;
  bool colPairIndexValid = false;
  void buildColPairIndex();
  // Whether col is the multiplier (second member) of a pair or row pair.
  bool isPairMultiplier(HighsInt col);

  // flag marking rows that are the primal side of a row-based complementarity
  // pair (row_i, lambda_i).  These rows are branched on (forced active), so
  // presolve must not remove them or use them to substitute a variable;
  // bound tightening on them is still allowed.
  std::vector<uint8_t> rowComplMember;
  // Fix values of complementarity-member columns that presolve removed
  // (recorded by removeFixedCol).  A member column can only leave the problem
  // at a fixed value (it is protected from substitution), and this value
  // decides whether its pair is resolved (fixed at zero) or forces the
  // partner to zero (fixed strictly positive).  Cleared on shrinkProblem,
  // where all remaining entries refer to pairs that were dropped anyway.
  std::unordered_map<HighsInt, double> complColFixValue;
  // Set in removeRow when a complementarity row is deleted in a state that
  // already satisfies its pair: dual pinned at zero, or residual identically
  // zero (equality).  dropResolvedComplementarityPairs consults this instead
  // of re-deriving the reason later, which does not work -- by release time a
  // batch of reductions has run and the row's bounds no longer describe its
  // state at deletion.
  std::vector<uint8_t> complRowDeletedResolved;

  // For a complementarity row, its dual column (-1 otherwise).  A complementarity
  // row may be removed as redundant only once this dual is fixed to zero.
  std::vector<HighsInt> rowComplDual;

  // Template-aware DuplicateColumn merge veto (aggregate_root SD templates,
  // column-list mode).  remapSdTemplate can rescue a merged pair only when
  // it appears PROPORTIONALLY (by the merge scale) in every template form
  // and, for multiplier columns, when the two links' expr forms close the
  // link-merge algebra; and the pairwise rewrite cannot rescue CHAINED
  // merges (the merged slot re-merging leaves the captured z expression
  // poisoned).  Those exact merges are vetoed here -- skipping a reduction
  // is always sound, and everything else about the merge is untouched.
  // State is built lazily on the first candidate; no template => zero cost.
  bool sdTplVetoBuilt = false;
  bool sdTplVetoActive = false;
  // original col -> aggregated per-form coefficients (form ids enumerate
  // base and every link's expr/expr2 in order)
  std::unordered_map<HighsInt, std::map<HighsInt, double>> sdTplCoef;
  // original multiplier col -> row-link ordinal in the ORIGINAL link list
  std::unordered_map<HighsInt, HighsInt> sdTplUcolLink;
  // original cols that survived an allowed template-support merge; a second
  // merge on them would form an unrescuable chain
  std::set<HighsInt> sdTplMergedSurvivor;
  // original template-support cols that a transformColumn (scale/shift)
  // touched: a LATER merge on them composes the transform under the pair
  // rewrite's original-space substitution, which no pairwise identity
  // rescues -- veto, mirroring the map builder's
  // pre-merge-transform guard.
  std::set<HighsInt> sdTplTransformedCol;
  // Build the veto index once (idempotent); shared by the merge veto and
  // the transformColumn tracking above.
  void ensureSdTplVetoIndex();
  // true iff the candidate pair must not merge (call only from the
  // kMergeParallelCols application site)
  bool sdTemplateVetoesMerge(
      const presolve::PostsolveStack& postsolve_stack, HighsInt col,
      HighsInt duplicateCol, double colScale);

  // flags to skip repeated single-equation handling (dual fixing) on unchanged
  // rows
  std::vector<uint8_t> singleEquationChecked;

  std::vector<uint16_t> numProbes;

  int64_t probingContingent;
  HighsInt probingNumDelCol;

  // The state only the complementarity presolve reads and writes
  // (beers/presolve/ComplPresolveState.h).
  ComplPresolveState complState_;
  HighsInt numProbed;

  // counters for number of deleted rows and columns
  HighsInt numDeletedRows;
  HighsInt numDeletedCols;

  // store old problem sizes to compute percentage reductions in
  // presolve loop
  HighsInt oldNumCol;
  HighsInt oldNumRow;
  bool probingEarlyAbort;

  enum class Result {
    kOk,
    kPrimalInfeasible,
    kDualInfeasible,
    kStopped,
  };

  struct StatusResult {
   private:
    bool my_flag;
    Result my_result;

   public:
    // clang-format off
    StatusResult(bool flag) : my_flag(flag), my_result(Result::kOk) {};
    // clang-format on
    StatusResult(Result result) : my_result(result) {
      my_flag = (result == Result::kOk);
    };
    explicit operator bool() const { return my_flag; };
    explicit operator Result() const { return my_result; };
  };

  HighsPresolveStatus presolve_status_;
  HPresolveAnalysis analysis_;

  // private functions for different shared functionality and matrix
  // modification

  void link(HighsInt pos);

  void unlink(HighsInt pos);

  void markChangedRow(HighsInt row);

  void markChangedCol(HighsInt col);

  double getMaxAbsColVal(HighsInt col) const;

  // The coefficient of col in row, 0 if there is none.
  double getEntry(HighsInt row, HighsInt col) const;

  double getMaxAbsRowVal(HighsInt row) const;

  // Whether a move of col by distance changes the activity of each of its
  // rows by at most the feasibility tolerance.  A small distance is not
  // enough: a coefficient of 1e4 turns 1e-4 into a unit.
  bool isMoveWithinRowTolerance(HighsInt col, double distance) const;

  // The same with the objective as a further row.
  bool isMoveWithinTolerance(HighsInt col, double distance) const;

  bool checkUpdateColImpliedBounds(HighsInt row, double* rowLower = nullptr,
                                   double* rowUpper = nullptr) const;

  Result updateColImpliedBounds(HighsInt row, HighsInt col, double val);

  Result updateColImpliedBounds(HighsInt row);

  bool checkUpdateRowDualImpliedBounds(HighsInt col,
                                       double* dualRowLower = nullptr,
                                       double* dualRowUpper = nullptr) const;

  void updateRowDualImpliedBounds(HighsInt row, HighsInt col, double val);

  void updateRowDualImpliedBounds(HighsInt col);

  void resetColImpliedBounds(HighsInt col, HighsInt row = -1);

  void resetRowDualImpliedBounds(HighsInt row, HighsInt col = -1);

  void resetColImpliedBoundsDerivedFromRow(HighsInt row);

  void resetColImpliedBoundsDerivedFromRowSide(HighsInt row, bool isLowerSide,
                                               HighsInt skipCol = -1);

  void resetRowDualImpliedBoundsDerivedFromCol(HighsInt col);

  void resetRowDualImpliedBoundsIfDualSideLost(HighsInt col, bool isLowerBound);

  bool rowCoefficientsIntegral(HighsInt row, double scale) const;

  bool isImpliedFree(HighsInt col) const;

  bool isDualImpliedFree(HighsInt row) const;

  void dualImpliedFreeGetRhsAndRowType(HighsInt row, double& rhs,
                                       PostsolveStack::RowType& rowType,
                                       bool relaxRowDualBounds = false);

  bool isEquation(HighsInt row) const;

  bool isRanged(HighsInt row) const;

  bool isRedundant(HighsInt row) const;

  // An integer column with bounds [0, 1].
  bool isBinary(HighsInt col) const {
    return model->integrality_[col] == HighsVarType::kInteger &&
           model->col_lower_[col] == 0.0 && model->col_upper_[col] == 1.0;
  }

  bool yieldsImpliedLowerBound(HighsInt row, double val) const;

  bool yieldsImpliedUpperBound(HighsInt row, double val) const;

  bool isImpliedEquationAtLower(HighsInt row) const;

  bool isImpliedEquationAtLower(HighsInt row, double implDualLower) const;

  bool isImpliedEquationAtUpper(HighsInt row) const;

  bool isImpliedEquationAtUpper(HighsInt row, double implDualUpper) const;

  void resetRowDualImpliedBoundsDerivedFromRowCols(HighsInt row);

  StatusResult isImpliedIntegral(HighsInt col);

  StatusResult isImpliedInteger(HighsInt col) const;

  StatusResult convertImpliedInteger(HighsInt col, HighsInt row = -1,
                                     bool skipInputChecks = false);

  bool isLowerImplied(HighsInt col) const;

  bool isLowerStrictlyImplied(HighsInt col) const;

  bool isUpperImplied(HighsInt col) const;

  // Whether the rows imply the bound of col for a reduction that fixes
  // another column and lets col take over its part in the rows.  The implied
  // bound may pass the bound by the feasibility tolerance (isLowerImplied),
  // but col cannot follow it there, and the rows then miss that distance
  // times the coefficient of col: it has to be within the tolerance as well.
  bool isLowerImpliedInRows(HighsInt col) const;

  bool isUpperImpliedInRows(HighsInt col) const;

  bool isUpperStrictlyImplied(HighsInt col) const;

  bool isStrictlyImpliedForDual(HighsInt col, bool isLowerBound) const;

  // Bound-redundancy answers for DUAL consumers (modifyImpliedRowDualBound):
  // identical to isLower/isUpperImplied except that a complementarity member
  // is never redundant on the strength of an implied bound.  Do not collapse
  // these back into the plain predicates -- see the comment in
  // PresolveImpliedBounds.cpp.
  bool isLowerImpliedForDual(HighsInt col) const;

  bool isUpperImpliedForDual(HighsInt col) const;

  HighsInt countFillin(HighsInt row);

  void reinsertEquation(HighsInt row);

  // Apply every queued re-key (see pendingEqReinsert).
  void flushEquationReinserts();

  // RAII guard for the three functions that iterate `equations`: flushes the
  // queue and forces eager re-keying while the reader is running.
  struct EquationReadScope {
    Presolver& hp;
    bool prev;
    explicit EquationReadScope(Presolver& hp) : hp(hp), prev(hp.eqDeferActive) {
      hp.flushEquationReinserts();
      hp.eqDeferActive = false;
    }
    ~EquationReadScope() { hp.eqDeferActive = prev; }
  };

  void clearLiftingOpportunities(HighsInt row) {
    auto search = liftingOpportunities.find(row);
    if (search != liftingOpportunities.end()) search->second.clear();
  };

#ifndef NDEBUG
  void debugPrintRow(PostsolveStack& postsolve_stack, HighsInt row);
#endif

  HighsInt findNonzero(HighsInt row, HighsInt col);

  bool okFromCSC(const std::vector<double>& Aval,
                 const std::vector<HighsInt>& Aindex,
                 const std::vector<HighsInt>& Astart);

  bool okFromCSR(const std::vector<double>& ARval,
                 const std::vector<HighsInt>& ARindex,
                 const std::vector<HighsInt>& ARstart);

  void toCSC(std::vector<double>& Aval, std::vector<HighsInt>& Aindex,
             std::vector<HighsInt>& Astart);

  void getRowPositions(HighsInt row,
                       std::vector<HighsInt>& myrowpositions) const;

  void storeRow(HighsInt row);

  HighsTripletPositionSlice getStoredRow() const;

  HighsTripletListSlice getColumnVector(HighsInt col) const;

  HighsTripletTreeSlicePreOrder getRowVector(HighsInt row) const;

  HighsTripletTreeSliceInOrder getSortedRowVector(HighsInt row) const;

  void markRowDeleted(HighsInt row);

  void markColDeleted(HighsInt col);

  Result fixColToLower(PostsolveStack& postsolve_stack, HighsInt col);

  Result fixColToUpper(PostsolveStack& postsolve_stack, HighsInt col);

  void fixColToZero(PostsolveStack& postsolve_stack, HighsInt col);

  Result transformColumn(PostsolveStack& postsolve_stack, HighsInt col,
                         double scale, double constant);

  void scaleStoredRow(HighsInt row, double scale, bool integral = false);

  void substitute(HighsInt row, HighsInt col, double rhs);

  // Whether sum, a sum of two coefficients the larger of which is term, is
  // rounding error of a cancellation.  Rounding leaves about 1e-16 of the
  // terms per operation; a sum above 1e-12 of them is a coefficient of the
  // model, however small it is.
  static bool isCancellation(double sum, double term) {
    return std::abs(sum) <= 1e-12 * std::abs(term);
  }

  // What a reduction loses that takes cost as zero: its size times range, the
  // amount its column can move.  0 if cost is the rounding error of a number
  // of size term; costs collect it over many substitutions.
  static double costLossOf(double cost, double term, double range) {
    constexpr double kCostRounding = 1e-10;
    if (std::abs(cost) <= kCostRounding * std::max(1.0, std::abs(term)))
      return 0.0;
    return std::abs(cost) * range;
  }

  // The same for diff, the difference of two coefficients that are to count as
  // equal.  Rows and columns that nearly agree make the LPs hard to solve, so
  // an infinite range, which bounds no loss, counts as no loss here.
  static double coefLossOf(double diff, double term, double range) {
    if (range == kHighsInf ||
        isCancellation(diff, std::max(1.0, std::abs(term))))
      return 0.0;
    return std::abs(diff) * range;
  }

  double maxAbsColValue(HighsInt col) const {
    return std::max(std::abs(model->col_lower_[col]),
                    std::abs(model->col_upper_[col]));
  }

  // Whether substituting col through row leaves a coefficient at or below
  // small_matrix_value in another row that is no rounding error, or a cost
  // that matters on the range of its column.  It would be dropped (addToMatrix,
  // substitute), and an LP solver ignores such a matrix entry; on a wide or
  // unbounded column that changes the feasible set or the optimum.
  bool substitutionLosesEntry(HighsInt row, HighsInt col) const;

  // The same for the objective alone, which is all a singleton column changes.
  bool substitutionLosesCost(HighsInt row, HighsInt col) const;

  Result changeColUpper(HighsInt col, double newUpper);

  Result changeColLower(HighsInt col, double newLower);

  Result changeColBounds(HighsInt col, double newLower, double newUpper);

  Result checkColBounds(HighsInt col, bool* isFixed = nullptr);

  void changeRowDualUpper(HighsInt row, double newUpper);

  void changeRowDualLower(HighsInt row, double newLower);

  void changeImplColUpper(HighsInt col, double newUpper, HighsInt originRow);

  void changeImplColLower(HighsInt col, double newLower, HighsInt originRow);

  void changeImplRowDualUpper(HighsInt row, double newUpper,
                              HighsInt originCol);

  void changeImplRowDualLower(HighsInt row, double newLower,
                              HighsInt originCol);

  // The factor by which scaleMIP multiplies a row or column whose largest
  // entry is maxAbsVal and whose smallest is minAbsVal: the power of two that
  // brings maxAbsVal closest to 1, or 1 (no scaling) if that would put
  // minAbsVal at or below minScaledVal (or small_matrix_value, if larger).
  //
  // The LPs drop an entry at or below kLpDropTolerance, whatever the option
  // says, and on an unbounded or wide column that changes the feasible set.
  // A row with a multiplier needs more.  It is a stationarity row and holds
  // within the feasibility tolerance: 3e7 lambda - mu = 3 scaled to
  // 0.9 lambda - 3e-8 mu = 9e-8 holds at lambda = 0, and the follower
  // constraint of lambda then need not be tight.  Other rows keep the lower
  // bound: a big-M row x - M v <= 0 left unscaled beside rows of ordinary
  // size loses optima (synth_scale_big_m).
  static constexpr double kMinMultiplierRowVal = 1e-7;
  static constexpr double kLpDropTolerance = 1e-9;
  double finalScale(double maxAbsVal, double minAbsVal,
                    double minScaledVal) const;

  Result applyConflictGraphSubstitutions(PostsolveStack& postsolve_stack,
                                         HighsInt& numDelCol,
                                         VariableDomain* domain = nullptr);

  Result fastPresolveLoop(PostsolveStack& postsolve_stack);

  // Complementarity bound tightening: for each pair (s, λ), if lb(s) > 0
  // can be proved from row activity bounds, fix ub(λ) = 0.  Written via
  // changeColUpper so affected rows are automatically queued for the next
  // presolveChangedRows pass.
  // The option bilevel_presolve_compl_tightening=off skips the tightening
  // (the C2 scratch pass, the C3 member upper bounds and the pair-rule
  // fixpoint) and runs only the tail below.
  Result complementarityBoundTighten(PostsolveStack& postsolve_stack);
  // Its tail: the C5 redundancy release, then the release of the resolved
  // pairs (bookkeeping, always run; see releaseResolvedComplementarityPairs).
  Result complementarityReleaseTail(PostsolveStack& postsolve_stack);

  // Up-front complementarity infeasibility prescan (bilevel_presolve_compl_prescan,
  // default ON).  Read-only: it commits nothing and returns either kOk or
  // kPrimalInfeasible, so the reduction order of a feasible run is
  // bit-identical to a run without it.  See the definition for the proof.
  Result complInfeasiblePrescan();

  // The C2 scratch fixpoint FBBT pass of complementarityBoundTighten (see
  // the soundness contract at the definition).
  void complScratchFbbt(ComplScratchBounds& scratch);

  // Early free-dual upper-bound pass, before initialRowAndColPresolve (see
  // the definition): commits finite scratch ubs on the follower's free
  // duals so complInfeasiblePrescan can read them.
  Result complFreeDualUbPass(PostsolveStack& postsolve_stack);

  // Pin `row` active at a complementarity pair's reference side (bound_val on
  // the at_upper side), making it an equality: drop the inequality's dual
  // sign claim (freeing both sides is always sound; the claim would be
  // invalid when the pin comes from the complementarity certificate) and
  // enter the newly created equation into the equation set (reinsertEquation
  // only handles rows that are already in it).
  void pinRowActive(HighsInt row, double bound_val, bool at_upper);

  // Scale-aware certificate margin of a row for the complementarity
  // certificates, eps * max(1, 10 * live row scale); rowScaleCache is the
  // caller-owned per-tighten-call cache (see the definition for why per-call
  // caching is safe).
  double complCertMargin(
      HighsInt row, std::unordered_map<HighsInt, double>& rowScaleCache) const;

  // Fresh implied bounds of a column from the rows it appears in, for the
  // complementarity certificates (see the soundness contract at the
  // definition): lb/ub are additionally seeded from the scratch bounds when
  // the scratch pass ran; lbHard/ubHard carry the scratch-free (pre-C2)
  // certificate alongside.
  void complFreshImpliedBounds(HighsInt col, const ComplScratchBounds& scratch,
                               std::unordered_map<HighsInt, double>& rowScaleCache,
                               double& lb, double& ub, double& lbHard,
                               double& ubHard);

  // bilevel_presolve_compl_redundancy (default on): "vacuous-dual"
  // pair-redundancy release.  A pair (s, lambda) -- column- or row-based --
  // is released by fixing lambda := 0 when a per-column mapping certificate
  // shows that EVERY feasible point of the current pair-constrained model
  // can be replaced by one with identical (x, y) (hence identical
  // objective), lambda = 0, and all pairs still satisfied.  See the
  // definition for the full certificate and docs/ll_presolve_spec.md for the
  // soundness spec.  Called at the end of complementarityBoundTighten's
  // fixpoint; fixes are committed through the standard changeColUpper path
  // so the release sweep drops the pairs.  numFixed is incremented per
  // released lambda.
  Result complRedundancyRelease(PostsolveStack& postsolve_stack,
                                size_t& numFixed);

  // Release complementarity pairs that presolve has resolved: force the
  // partner of a side that is bounded away from zero, then drop every pair
  // with a side pinned at zero (releasing the surviving side to the generic
  // reductions).  Runs at the end of complementarityBoundTighten.
  Result releaseResolvedComplementarityPairs();

  // The flags-only part of the release: erase resolved pairs from the model's
  // pair vectors and clear colComplMember/rowComplMember/rowComplDual for the
  // members that no longer participate in any live pair.  No bound changes.
  // Safe to call from shrinkProblem.
  void dropResolvedComplementarityPairs();

  // True if this side of a complementarity pair is pinned at zero (fixed by
  // bounds, or removed at fix value zero), i.e. the pair is resolved.
  // Valid for the DUAL side of any pair; for the PRIMAL (s) side use the
  // pair-aware twins below, which measure against the pair's reference
  // bound instead of zero.
  bool complSideFixedAtZero(HighsInt col) const;

  // The value up to which the dual `col` of a row pair counts as zero: the
  // feasibility tolerance over the pair's dual_weight in this column's scale.
  // Every rule that fixes such a dual, or drops its pair or its row, asks here.
  // The tolerance itself will do where a small dual only skips a rule, and for
  // the dual of a column pair, whose entries are 1.
  double dualZeroTolerance(HighsInt col) const {
    if (dualWeight.empty()) return primal_feastol;
    const HighsInt orig = runPostsolveStack->getOrigColIndex(col);
    if (dualWeight[orig] == 0.0) return primal_feastol;
    return primal_feastol /
           (dualWeight[orig] * runPostsolveStack->columnScale(orig));
  }
  // by original column, 0 if it is the dual of no row pair; empty if there is
  // no row pair
  std::vector<double> dualWeight;

  // True if this side of a complementarity pair is bounded away from zero by
  // a committed hard bound (or was removed at a strictly positive fix value),
  // i.e. the partner side must be zero.  Implied/soft bounds do not count.
  // Dual-side only, as above.
  bool complSidePositive(HighsInt col) const;

  // Residual-based twins for the PRIMAL side of a (possibly bound-aware)
  // pair: the residual is `first`'s distance from the pair's reference
  // bound (see HighsLp::ComplementarityPair), and these test that
  // residual where the col-based twins test the value.  For a
  // lower-side pair with bound_val == 0 they reduce to the twins exactly.
  bool complPrimalSideResolved(
      const HighsLp::ComplementarityPair& pair) const;
  bool complPrimalSidePositive(
      const HighsLp::ComplementarityPair& pair) const;

  // Probing on complementarity pairs: tentatively impose each side of a
  // pair's disjunction (dual = 0 / slack = 0 or row active), propagate with a
  // temporary bound overlay, and commit what holds regardless: a side whose
  // assumption is infeasible forces the other side; bounds tightened under
  // BOTH assumptions are valid for the complementarity-feasible set and are
  // committed (this can derive finite bounds on otherwise unbounded duals).
  // numCommits reports how many bounds/fixings were committed.
  Result complementarityProbing(HighsInt& numCommits);

  // True if column is a member of a complementarity pair and so must be kept
  // (not substituted out or fixed) by presolve.
  bool isComplMember(HighsInt col) const {
    return !colComplMember.empty() && colComplMember[col];
  }

  // True if row is the primal side of a row-based complementarity pair and so
  // must be kept (not removed or used as a substitution row) by presolve.
  bool isComplRow(HighsInt row) const {
    return !rowComplMember.empty() && rowComplMember[row];
  }

  // dualFixing may fix `col` by locks even under complementarity
  // (bilevel_presolve_compl_dual_fixing): no pair member, in no pair row.
  bool complDualFixExempt(HighsInt col) const;

  // True when DELETING `row` would relax the model: it is the primal side of
  // a row pair whose dual is not already pinned at zero.  Every row-deleting
  // path must refuse in that case -- the row carries the slack the
  // complementarity condition is stated over, so removing it drops the pair
  // in remapComplementarityPairs and the solver may then report a relaxed
  // optimum as "Optimal".
  //
  // Named because the plain `isComplRow(row)` skip is NOT the same test and
  // is not interchangeable with it: this one still permits deletion once the
  // dual is fixed at 0, which is what keeps ordinary redundant-row removal
  // working on solved pairs.  A row-deleting path guarded by neither test
  // relaxes the model: guarding one removed 31 model relaxations under
  // -r mip-lp.  Use this
  // predicate at any new site that removes a row, so "which deleting paths
  // are guarded?" is one grep rather than an audit.
  bool complDeletionRelaxesModel(HighsInt row) const {
    return isComplRow(row) &&
           !(rowComplDual[row] >= 0 &&
             model->col_upper_[rowComplDual[row]] <=
                 dualZeroTolerance(rowComplDual[row]));
  }

  // True if the model carries complementarity pairs.  In that case the LP
  // relaxation omits complementarity (enforced later by branching), so the
  // LP optimum is not the problem being solved and *dual* presolve reductions
  // (dual fixing, dominated/forcing columns, dual-implied bound tightening)
  // are unsound: they may fix variables off the value the true optimum needs.
  // Only primal reductions (bound tightening, redundant rows) remain valid.
  bool hasComplementarity() const {
    return model != nullptr && model->bilevel_.hasComplementarityPairs();
  }

  // Capacity-cut guard: true on the main MIP of a model whose
  // capacity-cut links are published; there is no switch.
  // The lazy capacity cuts are valid only at one representative optimal
  // follower dual, so a reduction that keeps only SOME optimal points by an
  // objective or dual argument could keep none at which the cuts hold.  The
  // guard switches off the reductions of Presolver whose composition with
  // the cuts is not shown safe (the dual reductions that dualReductionsBanned()
  // gates, the dominance cases of the parallel columns, the dual detection
  // of implied integers, the objective-based fixing of any column but
  // an untransformed primal one, and the C5 redundant-pair release in
  // complRedundancyRelease).  The reductions valid for every feasible
  // point and the lock-based fixing of untransformed primal columns stay.
  // Lifting for probing is not covered; it never runs
  // (mip_lifting_for_probing stays at -1).  Proof, under the assumptions stated
  // there: docs/sd_capacity_bound.md, "The capacity cut composed with the
  // solver's reductions".
  bool capacityGuard() const;

  // The blanket ban of dual (existence-based) reductions: under
  // complementarity (see hasComplementarity()) and under the capacity guard.
  bool dualReductionsBanned() const {
    return hasComplementarity() || capacityGuard();
  }

  // Under the capacity guard: the objective-based fixing (lock-based dual
  // fixing, empty column) of `col`, a column of the current model, is
  // refused unless it is an untransformed primal column.
  bool capacityGuardKeepsCol(const PostsolveStack& postsolve_stack,
                             HighsInt col) const;

  Result presolve(PostsolveStack& postsolve_stack);

  // Stops at the time limit.
  Result checkTimeLimit();

  // The time-limit check of a loop whose iterations can be long without a
  // reduction, for which checkLimits (once per 1024 reductions) reads the
  // clock too rarely.  Reads it when iteration & (interval - 1)
  // is 0 (interval a power of two); at the limit, logs the loop at dev level
  // and returns kStopped.  Call it only where a stop leaves no reduction
  // half applied.
  Result checkLoopTimeLimit(size_t iteration, size_t interval,
                            const char* loop);

  // The column loops that call colPresolve check once per this many columns:
  // a singleton column in a long row can cost a scan of that row.
  static constexpr size_t kColLoopTimeCheckInterval = 64;
  // enumerateSolutions checks once per this many branch or backtrack steps
  // of a row's enumeration: a leaf propagates the domain.
  static constexpr size_t kEnumerationTimeCheckInterval = 16;
  // removeDependentEquations stops its factorization once it has visited
  // this many matrix entries, which bounds the search to a few seconds.
  static constexpr double kDependentEquationsWorkLimit = 3.2e9;

  Result checkLimits(PostsolveStack& postsolve_stack);

  void storeCurrentProblemSize();

  double problemSizeReduction() const;

  void computeColBounds(HighsInt col, HighsInt boundCol = -1,
                        double boundColValue = -kHighsInf,
                        HighsInt boundColCoeffPattern = 0,
                        double* lowerBound = nullptr,
                        double* upperBound = nullptr,
                        double* worstCaseLowerBound = nullptr,
                        double* worstCaseUpperBound = nullptr);

  template <typename storageFormat>
  HighsCDouble computeDynamism(const HighsMatrixSlice<storageFormat>& vector);

  inline bool silentLog() const;

  // Deterministic work counter: matrix entries inserted into or removed
  // from the row and column structures (link / unlink), the loading
  // included.  Only ever added to; no reduction reads it.  A finite
  // matrix_edit_limit_ stops the run (Result::kStopped, as the reduction
  // limit does) at the next limit check past it.
  double matrix_edits_ = 0.0;
  double matrix_edit_limit_ = kHighsInf;
  // Set when checkTimeLimit stopped the run (time limit or tree stop).
  bool time_limit_stopped_ = false;
  // Set while finaliseProbing applies what the enumeration found before a
  // time-limit stop.  checkLimits then does not read the clock,
  // which is past the limit, so every fixing and substitution of the
  // finished rows reaches the model; the reduction and work limits still
  // apply.
  bool finishing_after_time_stop_ = false;

 public:
  double matrixEdits() const { return matrix_edits_; }
  void setMatrixEditLimit(double limit) { matrix_edit_limit_ = limit; }

  // for LP presolve
  bool okSetInput(HighsLp& model_, const BeersOptions& options_,
                  const HighsInt presolve_reduction_limit,
                  HighsTimer* timer = nullptr);

  // for MIP presolve
  bool okSetInput(BranchAndBound& mipsolver,
                  const HighsInt presolve_reduction_limit);

  HighsInt numNonzeros() const { return int(Avalue.size() - freeslots.size()); }

  // The nonzeros of a row, for checks of a single rule from outside.
  void getRowEntries(HighsInt row, std::vector<HighsInt>& index,
                     std::vector<double>& value) const {
    index.clear();
    value.clear();
    for (const HighsSliceNonzero& nz : getRowVector(row)) {
      index.push_back(nz.index());
      value.push_back(nz.value());
    }
  }

  // The explicit dual bounds of a row, for checks of a single rule from
  // outside.
  std::pair<double, double> getRowDualBounds(HighsInt row) const {
    return {rowDualLower[row], rowDualUpper[row]};
  }

  // Whether a rule may treat row as tight although its activity can still move
  // by slack.  Any of its columns may have to take the slack up, over its
  // coefficient: that move has to be within the tolerance for the column, its
  // rows and the objective.  Several columns share the slack, so they stay
  // within the tolerance together if each of them does with all of it.  A fixed
  // column does not move, so its other rows and its cost do not count.  The
  // slack stays in the row then, where later rules measure it in the unit of a
  // column, so its distance counts all the same.
  bool isRowSlackNegligible(HighsInt row, double slack) const;

  // The interval rounds of complScratchFbbt over `rows` (nullptr = all rows);
  // shared with complFreeDualUbPass, and open for checks of its bounds from
  // outside.
  void complScratchFbbtRounds(ComplScratchBounds& scratch, HighsInt rounds,
                              const std::vector<HighsInt>* rows);

  void scaleRow(HighsInt row, double scale, bool integral = false);

  // Scales the rows and continuous columns of the final model by powers of
  // two (finalScale); no entry is lost.
  Result scaleMIP(PostsolveStack& postsolve_stack);

  Result shrinkProblem(PostsolveStack& postsolve_stack);

  void addToMatrix(const HighsInt row, const HighsInt col, const double val);

  // Negates each row -x - y - ... >= -1 on binaries.  Clique extraction
  // records a row as the origin of its clique only in the form
  // x + y + ... <= 1, and clique merging deletes or extends only origin rows.
  void negateCliqueRows();

  Result prepareProbing(PostsolveStack& postsolve_stack, bool& firstCall);

  Result finaliseProbing(PostsolveStack& postsolve_stack, bool firstCall,
                         HighsInt& numVarsFixed, HighsInt& numBndsTightened,
                         HighsInt& numVarsSubstituted,
                         HighsInt& liftedNonZeros);

  std::pair<int64_t, HighsInt> computeProbingScore(HighsInt col) const;

  Result runProbing(PostsolveStack& postsolve_stack);

  Result liftingForProbing(PostsolveStack& postsolve_stack);

  Result dominatedColumns(PostsolveStack& postsolve_stack);

  // Make the new bounds [lb, ub] of a column equal where they cross.  The flags
  // say which of them are tighter than the model's; the caller has checked that
  // they cross by no more than the tolerance.
  void meetCrossedBounds(HighsInt col, double& lb, double& ub,
                         bool& lowerTightened, bool& upperTightened) const;

  Result doubletonEq(PostsolveStack& postsolve_stack, HighsInt row,
                     PostsolveStack::RowType rowType);

  Result singletonRow(PostsolveStack& postsolve_stack, HighsInt row);

  Result emptyCol(PostsolveStack& postsolve_stack, HighsInt col);

  Result singletonCol(PostsolveStack& postsolve_stack, HighsInt col);

  void substituteFreeCol(PostsolveStack& postsolve_stack, HighsInt row,
                         HighsInt col, bool relaxRowDualBounds = false);

  Result rowPresolve(PostsolveStack& postsolve_stack, HighsInt row);

  Result colPresolve(PostsolveStack& postsolve_stack, HighsInt col);

  Result detectDominatedCol(PostsolveStack& postsolve_stack, HighsInt col,
                            bool handleSingletonRows = true);

  void computeLocks(
      HighsInt col, bool considerObjective,
      std::function<bool(HighsInt, bool, bool)> lockCallback) const;

  Result dualFixing(PostsolveStack& postsolve_stack, HighsInt col);

  Result singletonColStuffing(PostsolveStack& postsolve_stack,
                              HighsInt col);

  Result enumerateSolutions(PostsolveStack& postsolve_stack);

  double computeImpliedLowerBound(HighsInt col, HighsInt boundCol = -1,
                                  double boundColValue = kHighsInf,
                                  HighsInt boundColCoeffPattern = 0);

  double computeImpliedUpperBound(HighsInt col, HighsInt boundCol = -1,
                                  double boundColValue = kHighsInf,
                                  HighsInt boundColCoeffPattern = 0);

  double computeWorstCaseLowerBound(HighsInt col, HighsInt boundCol = -1,
                                    double boundColValue = kHighsInf,
                                    HighsInt boundColCoeffPattern = 0);

  double computeWorstCaseUpperBound(HighsInt col, HighsInt boundCol = -1,
                                    double boundColValue = kHighsInf,
                                    HighsInt boundColCoeffPattern = 0);

  Result checkOriginalModelBounds();

  Result initialRowAndColPresolve(PostsolveStack& postsolve_stack);

  HighsModelStatus run(PostsolveStack& postsolve_stack);

  void substitute(HighsInt substcol, HighsInt staycol, double offset,
                  double scale);

  void removeFixedCol(HighsInt col);

  void removeFixedCol(HighsInt col, double fixval);

  void removeRow(HighsInt row);

  Result removeDependentEquations(PostsolveStack& postsolve_stack);

  Result removeDependentFreeCols(PostsolveStack& postsolve_stack);

  Result aggregator(PostsolveStack& postsolve_stack);

  Result removeRowSingletons(PostsolveStack& postsolve_stack);

  Result presolveColSingletons(PostsolveStack& postsolve_stack);

  Result presolveChangedRows(PostsolveStack& postsolve_stack);

  Result presolveChangedCols(PostsolveStack& postsolve_stack);

  Result removeDoubletonEquations(PostsolveStack& postsolve_stack);

  Result strengthenInequalities(PostsolveStack& postsolve_stack,
                                HighsInt& num_strenghtened);

  Result detectImpliedIntegers();

  Result detectParallelRowsAndCols(PostsolveStack& postsolve_stack);

  template <typename RowStorageFormat>
  Result equalityRowAddition(PostsolveStack& postsolve_stack,
                             HighsInt stayrow, HighsInt removerow, double scale,
                             const HighsMatrixSlice<RowStorageFormat>& vector);

  void extractVarBounds(HighsInt row);

  Result sparsify(PostsolveStack& postsolve_stack);

  void setRelaxedImpliedBounds();

  const HighsPresolveLog& getPresolveLog() const {
    return analysis_.presolve_log_;
  }

  HighsPresolveStatus getPresolveStatus() const { return presolve_status_; }

  bool zeroRowActivityFeasible() const;

  HighsInt debugGetCheckCol() const;
  HighsInt debugGetCheckRow() const;

  Result presolveRuleTest(PostsolveStack& postsolve_stack);
  Result presolveRuleTestColStuffing(PostsolveStack& postsolve_stack);
};

// The small accessors and tests of Presolver, defined here so that every
// source file of Presolver can inline them.

inline bool Presolver::isLowerImplied(HighsInt col) const {
  return (model->col_lower_[col] == -kHighsInf ||
          implColLower[col] >= model->col_lower_[col] - primal_feastol);
}

inline bool Presolver::isLowerStrictlyImplied(HighsInt col) const {
  return (model->col_lower_[col] == -kHighsInf ||
          implColLower[col] > model->col_lower_[col] + primal_feastol);
}

inline bool Presolver::isUpperImplied(HighsInt col) const {
  return (model->col_upper_[col] == kHighsInf ||
          implColUpper[col] <= model->col_upper_[col] + primal_feastol);
}

inline bool Presolver::isUpperStrictlyImplied(HighsInt col) const {
  return (model->col_upper_[col] == kHighsInf ||
          implColUpper[col] < model->col_upper_[col] - primal_feastol);
}

inline bool Presolver::isLowerImpliedInRows(HighsInt col) const {
  return isLowerImplied(col) &&
         isMoveWithinRowTolerance(col,
                                  model->col_lower_[col] - implColLower[col]);
}

inline bool Presolver::isUpperImpliedInRows(HighsInt col) const {
  return isUpperImplied(col) &&
         isMoveWithinRowTolerance(col,
                                  implColUpper[col] - model->col_upper_[col]);
}

inline bool Presolver::isMoveWithinRowTolerance(HighsInt col,
                                                double distance) const {
  return !(distance > 0.0) || distance * getMaxAbsColVal(col) <= primal_feastol;
}

inline bool Presolver::isMoveWithinTolerance(HighsInt col,
                                             double distance) const {
  return isMoveWithinRowTolerance(col, distance) &&
         !(distance * std::abs(model->col_cost_[col]) > primal_feastol);
}

inline bool Presolver::isImpliedFree(HighsInt col) const {
  return isLowerImplied(col) && isUpperImplied(col);
}

inline bool Presolver::isEquation(HighsInt row) const {
  return (model->row_lower_[row] == model->row_upper_[row]);
}

inline bool Presolver::isRanged(HighsInt row) const {
  return (model->row_lower_[row] != -kHighsInf &&
          model->row_upper_[row] != kHighsInf);
}

inline bool Presolver::isRedundant(HighsInt row) const {
  const double lower = impliedRowBounds.getSumLower(row);
  const double upper = impliedRowBounds.getSumUpper(row);
  if (lower < model->row_lower_[row] - primal_feastol ||
      upper > model->row_upper_[row] + primal_feastol)
    return false;
  // Without an inequality the model is relaxed within the tolerance, no more.
  // An equation can have a multiplier that is not zero: other rows keep it,
  // and they rely on the columns where the equation puts them.
  return !isEquation(row) ||
         isRowSlackNegligible(row, std::max(model->row_lower_[row] - lower,
                                            upper - model->row_upper_[row]));
}

inline bool Presolver::yieldsImpliedLowerBound(HighsInt row, double val) const {
  return ((val < 0 && model->row_upper_[row] != kHighsInf) ||
          (val > 0 && model->row_lower_[row] != -kHighsInf));
}

inline bool Presolver::yieldsImpliedUpperBound(HighsInt row, double val) const {
  return yieldsImpliedLowerBound(row, -val);
}

inline bool Presolver::isImpliedEquationAtLower(HighsInt row) const {
  return isImpliedEquationAtLower(row, implRowDualLower[row]);
}

inline bool Presolver::isImpliedEquationAtLower(HighsInt row,
                                                double implDualLower) const {
  // if the given implied lower bound on a row dual is strictly positive then
  // the row is an implied equation (using its lower bound) due to
  // complementary slackness
  return model->row_lower_[row] != -kHighsInf &&
         implDualLower > options->dual_feasibility_tolerance;
}

inline bool Presolver::isImpliedEquationAtUpper(HighsInt row) const {
  return isImpliedEquationAtUpper(row, implRowDualUpper[row]);
}

inline bool Presolver::isImpliedEquationAtUpper(HighsInt row,
                                                double implDualUpper) const {
  // if the given implied upper bound on a row dual is strictly negative then
  // the row is an implied equation (using its upper bound) due to
  // complementary slackness
  return model->row_upper_[row] != kHighsInf &&
         implDualUpper < -options->dual_feasibility_tolerance;
}

inline void Presolver::markChangedRow(HighsInt row) {
  complState_.redundancy.touchRow(row);
  if (!changedRowFlag[row]) {
    changedRowIndices.push_back(row);
    changedRowFlag[row] = true;
  }
  singleEquationChecked[row] = false;
}

inline void Presolver::markChangedCol(HighsInt col) {
  complState_.redundancy.touchCol(col);
  if (!changedColFlag[col]) {
    changedColIndices.push_back(col);
    changedColFlag[col] = true;
  }
}

inline double Presolver::getMaxAbsColVal(HighsInt col) const {
  double maxVal = 0.0;

  for (const auto& nz : getColumnVector(col))
    maxVal = std::max(std::abs(nz.value()), maxVal);

  return maxVal;
}

inline HighsTripletListSlice Presolver::getColumnVector(HighsInt col) const {
  return HighsTripletListSlice(Arow.data(), Avalue.data(), Anext.data(),
                               colhead[col]);
}

inline HighsTripletTreeSlicePreOrder Presolver::getRowVector(
    HighsInt row) const {
  return HighsTripletTreeSlicePreOrder(
      Acol.data(), Avalue.data(), ARleft.data(), ARright.data(), rowroot[row]);
}

inline void Presolver::markColDeleted(HighsInt col) {
  assert(!colDeleted[col]);

  // prevents col from being added to change vector
  complState_.redundancy.touchCol(col);
  changedColFlag[col] = true;
  colDeleted[col] = true;
  ++numDeletedCols;
}

inline void
Presolver::storeRow(HighsInt row) { getRowPositions(row, rowpositions); }

inline HighsTripletPositionSlice Presolver::getStoredRow() const {
  return HighsTripletPositionSlice(Acol.data(), Avalue.data(),
                                   rowpositions.data(), rowpositions.size());
}

inline double Presolver::computeImpliedLowerBound(
    HighsInt col, HighsInt boundCol, double boundColValue,
    HighsInt boundColCoeffPattern) {
  double lowerBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern,
                   &lowerBound);
  return lowerBound;
}

inline double Presolver::computeImpliedUpperBound(
    HighsInt col, HighsInt boundCol, double boundColValue,
    HighsInt boundColCoeffPattern) {
  double upperBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   &upperBound);
  return upperBound;
}

inline double Presolver::computeWorstCaseLowerBound(
    HighsInt col, HighsInt boundCol, double boundColValue,
    HighsInt boundColCoeffPattern) {
  double lowerBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   nullptr, &lowerBound);
  return lowerBound;
}

inline double Presolver::computeWorstCaseUpperBound(
    HighsInt col, HighsInt boundCol, double boundColValue,
    HighsInt boundColCoeffPattern) {
  double upperBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   nullptr, nullptr, &upperBound);
  return upperBound;
}

inline Presolver::Result Presolver::checkTimeLimit() {
  assert(timer);
  if (options->time_limit < kHighsInf &&
      timer->read() >= options->time_limit) {
    time_limit_stopped_ = true;
    return Result::kStopped;
  }
  return Result::kOk;
}

inline void Presolver::removeFixedCol(HighsInt col) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  removeFixedCol(col, model->col_lower_[col]);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
}

inline bool Presolver::capacityGuard() const {
  return mipsolver != nullptr && !mipsolver->submip &&
         mipsolver->orig_model_ != nullptr &&
         !mipsolver->orig_model_->bilevel_.sd_capbound.links.empty();
}

}  // namespace presolve
#endif
