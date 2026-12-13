/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/presolve/HPresolve.h; modified for Beers.
/**@file presolve/HPresolve.h
 * @brief
 */
#ifndef PRESOLVE_BEERS_PRESOLVE_H_
#define PRESOLVE_BEERS_PRESOLVE_H_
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
#include "lp_data/BeersLp.h"
#include "lp_data/BeersOptions.h"
#include "mip/BeersMipSolver.h"
#include "presolve/HPresolveAnalysis.h"
#include "util/BeersCDouble.h"
#include "util/BeersHash.h"
#include "util/BeersHashTree.h"
#include "util/BeersLinearSumBounds.h"
#include "util/BeersMatrixSlice.h"

namespace presolve {

// Process-cumulative counts for the complementarity tighten's scratch FBBT
// pass (HPresolve::complScratchFbbt): tighten calls, passes skipped because
// the model exceeds the work budget (kComplFbbtBudget), passes
// skipped by the dry-out latch, and the finite member upper bounds the pass
// committed as hard bounds.  Reporting only (the Compl. presolve row).
void complScratchFbbtCounts(int64_t& calls, int64_t& budget_skips,
                            int64_t& dried_skips, int64_t& member_ub_commits,
                            int64_t& member_ub_suppressed);

// Process-cumulative counts for HPresolve::complFreeDualUbPass: free-dual
// upper bounds committed, passes skipped over budget, and its wall time.
// Reporting only (the Compl. presolve row).
void complFreeDualCounts(int64_t& ub_commits, int64_t& budget_skips,
                         double& secs);

class BeersPostsolveStack;

class HPresolve {
  // pointer to model and options that where presolved
  BeersLp* model;
  const BeersOptions* options;
  BeersTimer* timer;
  BeersMipSolver* mipsolver = nullptr;
  // The postsolve stack of the running presolve (set in run()), used to map
  // a row to its ORIGINAL index when its scaling is recorded for the MIP
  // (BeersMipSolverData::notePresolveRowScale).
  const BeersPostsolveStack* runPostsolveStack = nullptr;
  double primal_feastol;

  // triplet storage
  std::vector<double> Avalue;
  std::vector<BeersInt> Arow;
  std::vector<BeersInt> Acol;

  // linked list links for column based links for each nonzero
  std::vector<BeersInt> colhead;
  std::vector<BeersInt> Anext;
  std::vector<BeersInt> Aprev;

  // splay tree links for row based iteration and nonzero lookup
  std::vector<BeersInt> rowroot;
  std::vector<BeersInt> ARleft;
  std::vector<BeersInt> ARright;

  // length of rows and columns
  std::vector<BeersInt> rowsize;
  std::vector<BeersInt> rowsizeInteger;
  std::vector<BeersInt> rowsizeImplInt;
  std::vector<BeersInt> colsize;

  // vector to store the nonzero positions of a row
  std::vector<BeersInt> rowpositions;

  // stack to reuse free slots
  std::vector<BeersInt> freeslots;

  // vectors holding implied bounds on primal and dual variables as well as
  // their origins
  std::vector<double> implColLower;
  std::vector<double> implColUpper;
  std::vector<BeersInt> colLowerSource;
  std::vector<BeersInt> colUpperSource;
  std::vector<double> rowDualLower;
  std::vector<double> rowDualUpper;
  std::vector<double> implRowDualLower;
  std::vector<double> implRowDualUpper;
  std::vector<BeersInt> rowDualLowerSource;
  std::vector<BeersInt> rowDualUpperSource;
  std::vector<std::set<BeersInt>> colImplSourceByRow;
  std::vector<std::set<BeersInt>> implRowDualSourceByCol;

  // implied bounds on values of primal and dual rows computed from the bounds
  // of primal and dual variables
  BeersLinearSumBounds impliedRowBounds;
  BeersLinearSumBounds impliedDualRowBounds;

  std::vector<BeersInt> changedRowIndices;
  std::vector<uint8_t> changedRowFlag;
  std::vector<BeersInt> changedColIndices;
  std::vector<uint8_t> changedColFlag;

  std::vector<std::pair<BeersInt, BeersInt>> substitutionOpportunities;

  std::unordered_map<BeersInt,
                     BeersHashTree<std::pair<BeersInt, BeersInt>, double>>
      liftingOpportunities;

  // set with the sizes and indices of equation rows sorted by the size and a
  // vector to access there iterator positions in the set by index for quick
  // removal
  std::set<std::pair<BeersInt, BeersInt>> equations;
  std::vector<std::set<std::pair<BeersInt, BeersInt>>::iterator> eqiters;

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
  std::vector<BeersInt> pendingEqReinsert;
  std::vector<uint8_t> eqReinsertPending;
  std::vector<BeersInt> pendingEqKey;
  bool eqDeferActive = true;

  bool shrinkProblemEnabled;
  size_t reductionLimit;

  // Cache of BeersHashHelpers::sparse_index_pow(i) for i = 0, 1, ...: the
  // index factor the row/column hashing in detectParallelRowsAndCols would
  // otherwise re-derive with a modular exponentiation for every nonzero, twice.
  // The entries depend on nothing but the index (row and column indices share
  // the same table), so this is grow-only and never invalidated -- not even by
  // shrinkProblem, which only renumbers indices downwards.
  std::vector<std::uint64_t> sparseIndexPow;

  // vectors storing singleton rows and columns
  std::vector<BeersInt> singletonRows;
  std::vector<BeersInt> singletonColumns;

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
  std::vector<BeersInt> colPairStart;
  std::vector<BeersInt> colPairIndex;
  std::vector<BeersInt> colRowPairCount;
  bool colPairIndexValid = false;
  void buildColPairIndex();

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
  std::unordered_map<BeersInt, double> complColFixValue;
  // Set in removeRow when a complementarity row is deleted in a state that
  // already satisfies its pair: dual pinned at zero, or residual identically
  // zero (equality).  dropResolvedComplementarityPairs consults this instead
  // of re-deriving the reason later, which does not work -- by release time a
  // batch of reductions has run and the row's bounds no longer describe its
  // state at deletion.
  std::vector<uint8_t> complRowDeletedResolved;

  // For a complementarity row, its dual column (-1 otherwise).  A complementarity
  // row may be removed as redundant only once this dual is fixed to zero.
  std::vector<BeersInt> rowComplDual;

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
  std::unordered_map<BeersInt, std::map<BeersInt, double>> sdTplCoef;
  // original multiplier col -> row-link ordinal in the ORIGINAL link list
  std::unordered_map<BeersInt, BeersInt> sdTplUcolLink;
  // original cols that survived an allowed template-support merge; a second
  // merge on them would form an unrescuable chain
  std::set<BeersInt> sdTplMergedSurvivor;
  // original template-support cols that a transformColumn (scale/shift)
  // touched: a LATER merge on them composes the transform under the pair
  // rewrite's original-space substitution, which no pairwise identity
  // rescues (review finding C1) -- veto, mirroring the map builder's
  // pre-merge-transform guard.
  std::set<BeersInt> sdTplTransformedCol;
  // Build the veto index once (idempotent); shared by the merge veto and
  // the transformColumn tracking above.
  void ensureSdTplVetoIndex();
  // true iff the candidate pair must not merge (call only from the
  // kMergeParallelCols application site)
  bool sdTemplateVetoesMerge(
      const presolve::BeersPostsolveStack& postsolve_stack, BeersInt col,
      BeersInt duplicateCol, double colScale);

  // flags to skip repeated single-equation handling (dual fixing) on unchanged
  // rows
  std::vector<uint8_t> singleEquationChecked;

  std::vector<uint16_t> numProbes;

  int64_t probingContingent;
  BeersInt probingNumDelCol;

  // progress made by the last complementarityBoundTighten call (bound
  // commits + released pairs); keeps fastPresolveLoop iterating so the
  // generic reductions and the complementarity reductions feed each other
  // even when the per-round deletion percentage is small
  BeersInt complTightenProgress = 0;

  // Dry-out latch for the scratch FBBT pass of complementarityBoundTighten
  // (spec component C2): set once a scratch-equipped call fires no rule that
  // needed a scratch certificate, so the remaining tighten calls of this
  // presolve run skip the (potentially expensive, e.g. dense xu KKT) pass.
  // The certificates it would produce are monotone in the committed bounds,
  // so a pass that contributed nothing rarely pays on a re-run; a fresh
  // HPresolve run (e.g. after a MIP restart) starts re-armed.
  bool complFbbtDried = false;
  BeersInt numProbed;

  // counters for number of deleted rows and columns
  BeersInt numDeletedRows;
  BeersInt numDeletedCols;

  // store old problem sizes to compute percentage reductions in
  // presolve loop
  BeersInt oldNumCol;
  BeersInt oldNumRow;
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

  BeersPresolveStatus presolve_status_;
  HPresolveAnalysis analysis_;

  // private functions for different shared functionality and matrix
  // modification

  void link(BeersInt pos);

  void unlink(BeersInt pos);

  void markChangedRow(BeersInt row);

  void markChangedCol(BeersInt col);

  double getMaxAbsColVal(BeersInt col) const;

  double getMaxAbsRowVal(BeersInt row) const;

  bool checkUpdateColImpliedBounds(BeersInt row, double* rowLower = nullptr,
                                   double* rowUpper = nullptr) const;

  Result updateColImpliedBounds(BeersInt row, BeersInt col, double val);

  Result updateColImpliedBounds(BeersInt row);

  bool checkUpdateRowDualImpliedBounds(BeersInt col,
                                       double* dualRowLower = nullptr,
                                       double* dualRowUpper = nullptr) const;

  void updateRowDualImpliedBounds(BeersInt row, BeersInt col, double val);

  void updateRowDualImpliedBounds(BeersInt col);

  void resetColImpliedBounds(BeersInt col, BeersInt row = -1);

  void resetRowDualImpliedBounds(BeersInt row, BeersInt col = -1);

  void resetColImpliedBoundsDerivedFromRow(BeersInt row);

  void resetRowDualImpliedBoundsDerivedFromCol(BeersInt col);

  void resetRowDualImpliedBoundsIfDualSideLost(BeersInt col, bool isLowerBound);

  bool rowCoefficientsIntegral(BeersInt row, double scale) const;

  bool isImpliedFree(BeersInt col) const;

  bool isDualImpliedFree(BeersInt row) const;

  void dualImpliedFreeGetRhsAndRowType(BeersInt row, double& rhs,
                                       BeersPostsolveStack::RowType& rowType,
                                       bool relaxRowDualBounds = false);

  bool isEquation(BeersInt row) const;

  bool isRanged(BeersInt row) const;

  bool isRedundant(BeersInt row) const;

  bool yieldsImpliedLowerBound(BeersInt row, double val) const;

  bool yieldsImpliedUpperBound(BeersInt row, double val) const;

  bool isImpliedEquationAtLower(BeersInt row) const;

  bool isImpliedEquationAtUpper(BeersInt row) const;

  void resetRowDualImpliedBoundsDerivedFromRowCols(BeersInt row);

  StatusResult isImpliedIntegral(BeersInt col);

  StatusResult isImpliedInteger(BeersInt col) const;

  StatusResult convertImpliedInteger(BeersInt col, BeersInt row = -1,
                                     bool skipInputChecks = false);

  bool isLowerImplied(BeersInt col) const;

  bool isLowerStrictlyImplied(BeersInt col, double* tolerance = nullptr) const;

  bool isUpperImplied(BeersInt col) const;

  bool isUpperStrictlyImplied(BeersInt col, double* tolerance = nullptr) const;

  bool isStrictlyImpliedForDual(BeersInt col, bool isLowerBound) const;

  // Bound-redundancy answers for DUAL consumers (modifyImpliedRowDualBound):
  // identical to isLower/isUpperImplied except that a complementarity member
  // is never redundant on the strength of an implied bound.  Do not collapse
  // these back into the plain predicates -- see the comment in HPresolve.cpp.
  bool isLowerImpliedForDual(BeersInt col) const;

  bool isUpperImpliedForDual(BeersInt col) const;

  BeersInt countFillin(BeersInt row);

  void reinsertEquation(BeersInt row);

  // Apply every queued re-key (see pendingEqReinsert).
  void flushEquationReinserts();

  // RAII guard for the three functions that iterate `equations`: flushes the
  // queue and forces eager re-keying while the reader is running.
  struct EquationReadScope {
    HPresolve& hp;
    bool prev;
    explicit EquationReadScope(HPresolve& hp) : hp(hp), prev(hp.eqDeferActive) {
      hp.flushEquationReinserts();
      hp.eqDeferActive = false;
    }
    ~EquationReadScope() { hp.eqDeferActive = prev; }
  };

  void clearLiftingOpportunities(BeersInt row) {
    auto search = liftingOpportunities.find(row);
    if (search != liftingOpportunities.end()) search->second.clear();
  };

#ifndef NDEBUG
  void debugPrintRow(BeersPostsolveStack& postsolve_stack, BeersInt row);
#endif

  BeersInt findNonzero(BeersInt row, BeersInt col);

  bool okFromCSC(const std::vector<double>& Aval,
                 const std::vector<BeersInt>& Aindex,
                 const std::vector<BeersInt>& Astart);

  bool okFromCSR(const std::vector<double>& ARval,
                 const std::vector<BeersInt>& ARindex,
                 const std::vector<BeersInt>& ARstart);

  void toCSC(std::vector<double>& Aval, std::vector<BeersInt>& Aindex,
             std::vector<BeersInt>& Astart);

  void getRowPositions(BeersInt row,
                       std::vector<BeersInt>& myrowpositions) const;

  void storeRow(BeersInt row);

  BeersTripletPositionSlice getStoredRow() const;

  BeersTripletListSlice getColumnVector(BeersInt col) const;

  BeersTripletTreeSlicePreOrder getRowVector(BeersInt row) const;

  BeersTripletTreeSliceInOrder getSortedRowVector(BeersInt row) const;

  void markRowDeleted(BeersInt row);

  void markColDeleted(BeersInt col);

  Result fixColToLower(BeersPostsolveStack& postsolve_stack, BeersInt col);

  Result fixColToUpper(BeersPostsolveStack& postsolve_stack, BeersInt col);

  void fixColToZero(BeersPostsolveStack& postsolve_stack, BeersInt col);

  Result transformColumn(BeersPostsolveStack& postsolve_stack, BeersInt col,
                         double scale, double constant);

  void scaleRow(BeersInt row, double scale, bool integral = false);

  void scaleStoredRow(BeersInt row, double scale, bool integral = false);

  void substitute(BeersInt row, BeersInt col, double rhs);

  Result changeColUpper(BeersInt col, double newUpper);

  Result changeColLower(BeersInt col, double newLower);

  Result changeColBounds(BeersInt col, double newLower, double newUpper);

  Result checkColBounds(BeersInt col, bool* isFixed = nullptr);

  void changeRowDualUpper(BeersInt row, double newUpper);

  void changeRowDualLower(BeersInt row, double newLower);

  void changeImplColUpper(BeersInt col, double newUpper, BeersInt originRow);

  void changeImplColLower(BeersInt col, double newLower, BeersInt originRow);

  void changeImplRowDualUpper(BeersInt row, double newUpper,
                              BeersInt originCol);

  void changeImplRowDualLower(BeersInt row, double newLower,
                              BeersInt originCol);

  Result scaleMIP(BeersPostsolveStack& postsolve_stack);

  Result applyConflictGraphSubstitutions(BeersPostsolveStack& postsolve_stack,
                                         BeersInt& numDelCol);

  Result fastPresolveLoop(BeersPostsolveStack& postsolve_stack);

  // Complementarity bound tightening: for each pair (s, λ), if lb(s) > 0
  // can be proved from row activity bounds, fix ub(λ) = 0.  Written via
  // changeColUpper so affected rows are automatically queued for the next
  // presolveChangedRows pass.
  // The option bilevel_presolve_compl_tightening=off skips the tightening
  // (the C2 scratch pass, the C3 member upper bounds and the pair-rule
  // fixpoint) and runs only the tail below.
  Result complementarityBoundTighten(BeersPostsolveStack& postsolve_stack);
  // Its tail: the C5 redundancy release, then the release of the resolved
  // pairs (bookkeeping, always run; see releaseResolvedComplementarityPairs).
  Result complementarityReleaseTail(BeersPostsolveStack& postsolve_stack);

  // Up-front complementarity infeasibility prescan (bilevel_presolve_compl_prescan,
  // default ON).  Read-only: it commits nothing and returns either kOk or
  // kPrimalInfeasible, so the reduction order of a feasible run is
  // bit-identical to a run without it.  See the definition for the proof.
  Result complInfeasiblePrescan();

  // Scratch (never committed) bound state of complementarityBoundTighten's
  // C2 scratch fixpoint FBBT pass: filled by complScratchFbbt, read only by
  // the certificate tests of the same tighten call.  `valid` stays false
  // when the pass did not run (K == 0, dry-out latch set, or over budget).
  struct ComplScratchBounds {
    bool valid = false;
    // scratch column bounds over ALL non-deleted columns, members included
    std::vector<double> lb, ub;
    // Finite-part activity sums per row and the number of infinite
    // contributors per side (standard n_inf trick, so a column whose own
    // contribution is the only infinite one still gets a finite residual
    // and a single infinite bound does not poison the whole row).
    std::vector<double> actLo, actHi;
    std::vector<BeersInt> nInfLo, nInfHi;
  };

  // The C2 scratch fixpoint FBBT pass of complementarityBoundTighten (see
  // the soundness contract at the definition).
  void complScratchFbbt(ComplScratchBounds& scratch);
  // Its interval rounds over `rows` (nullptr = all rows); shared with
  // complFreeDualUbPass.
  void complScratchFbbtRounds(ComplScratchBounds& scratch, BeersInt rounds,
                              const std::vector<BeersInt>* rows);

  // Early free-dual upper-bound pass, before initialRowAndColPresolve (see
  // the definition): commits finite scratch ubs on the follower's free
  // duals so complInfeasiblePrescan can read them.
  Result complFreeDualUbPass(BeersPostsolveStack& postsolve_stack);
  // ORIGINAL-space mask of BilevelAnnotations::follower_free_duals,
  // built in okSetInput(mipsolver) from orig_model_; empty = pass off.
  std::vector<uint8_t> complFreeDualOrig_;

  // Reused per-call scratch of complementarityBoundTighten (rebuilt/cleared
  // at every call -- identical semantics to the former function-local
  // instances, promoted to members to avoid the per-call allocations).
  ComplScratchBounds complScratch_;
  std::unordered_map<BeersInt, double> complRowScaleCache_;

  // --- C5 (complRedundancyRelease) dirty-set memo -------------------------
  // The redundancy certificate of a pair reads ONLY: lambda's own column
  // state and pair role ("level 1"), plus, for each row lambda appears in,
  // that row's bounds/size/member flag and the state of the other columns in
  // it ("level 2").  Nothing else can change a DECLINE into a release.  The
  // memo below records a decline together with a hash of its level-1 inputs
  // and the pass it was taken at; on the next pass the certificate is
  // re-derived only when that hash moved or one of lambda's rows was touched
  // since.  Only DECLINES are memoized, so a (2^-64) hash collision can at
  // worst cost a release, never invent one.
  //
  // Level-2 dirt is carried by complC5RowTouch_ (stamped from markChangedRow
  // and the raw matrix edits) plus a deferred column channel: a column whose
  // own state changed marks every row it appears in at the next pass start
  // (a colsize/cost/integrality change is not otherwise announced to the
  // rows that read it).  Declines that reached the HELPER arm read rows
  // outside this neighbourhood and are deliberately not memoized.
  std::vector<uint64_t> complC5Hash_;
  std::vector<int64_t> complC5Pass_;
  std::vector<int64_t> complC5RowTouch_;
  std::vector<uint8_t> complC5ColDirty_;
  std::vector<BeersInt> complC5DirtyCols_;
  int64_t complC5PassCounter_ = 0;
  // dense per-column pair-role counts (replace the per-call hash containers)
  std::vector<BeersInt> complC5SecondCount_;
  std::vector<uint8_t> complC5IsFirst_;

  void complC5TouchRow(BeersInt row) {
    if (static_cast<size_t>(row) < complC5RowTouch_.size())
      complC5RowTouch_[row] = complC5PassCounter_;
  }
  void complC5TouchCol(BeersInt col) {
    if (static_cast<size_t>(col) < complC5ColDirty_.size() &&
        !complC5ColDirty_[col]) {
      complC5ColDirty_[col] = 1;
      complC5DirtyCols_.push_back(col);
    }
  }
  // Drop every memo: index remaps (shrinkProblem) and membership rebuilds
  // invalidate the per-index state wholesale.  The arrays are re-sized and
  // re-seeded by the next complRedundancyRelease pass.
  void complC5InvalidateMemo() {
    complC5Hash_.clear();
    complC5Pass_.clear();
    complC5RowTouch_.clear();
    complC5ColDirty_.clear();
    complC5DirtyCols_.clear();
  }

  // Pin `row` active at a complementarity pair's reference side (bound_val on
  // the at_upper side), making it an equality: drop the inequality's dual
  // sign claim (freeing both sides is always sound; the claim would be
  // invalid when the pin comes from the complementarity certificate) and
  // enter the newly created equation into the equation set (reinsertEquation
  // only handles rows that are already in it).
  void pinRowActive(BeersInt row, double bound_val, bool at_upper);

  // Scale-aware certificate margin of a row for the complementarity
  // certificates, eps * max(1, 10 * live row scale); rowScaleCache is the
  // caller-owned per-tighten-call cache (see the definition for why per-call
  // caching is safe).
  double complCertMargin(
      BeersInt row, std::unordered_map<BeersInt, double>& rowScaleCache) const;

  // Fresh implied bounds of a column from the rows it appears in, for the
  // complementarity certificates (see the soundness contract at the
  // definition): lb/ub are additionally seeded from the scratch bounds when
  // the scratch pass ran; lbHard/ubHard carry the scratch-free (pre-C2)
  // certificate alongside.
  void complFreshImpliedBounds(BeersInt col, const ComplScratchBounds& scratch,
                               std::unordered_map<BeersInt, double>& rowScaleCache,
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
  Result complRedundancyRelease(BeersPostsolveStack& postsolve_stack,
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
  bool complSideFixedAtZero(BeersInt col) const;

  // True if this side of a complementarity pair is bounded away from zero by
  // a committed hard bound (or was removed at a strictly positive fix value),
  // i.e. the partner side must be zero.  Implied/soft bounds do not count.
  // Dual-side only, as above.
  bool complSidePositive(BeersInt col) const;

  // Residual-based twins for the PRIMAL side of a (possibly bound-aware)
  // pair: the residual is `first`'s distance from the pair's reference
  // bound (see BeersLp::ComplementarityPair), and these test that
  // residual where the col-based twins test the value.  For a historic
  // lower-side pair with bound_val == 0 they reduce to the twins exactly.
  bool complPrimalSideResolved(
      const BeersLp::ComplementarityPair& pair) const;
  bool complPrimalSidePositive(
      const BeersLp::ComplementarityPair& pair) const;

  // Probing on complementarity pairs: tentatively impose each side of a
  // pair's disjunction (dual = 0 / slack = 0 or row active), propagate with a
  // temporary bound overlay, and commit what holds regardless: a side whose
  // assumption is infeasible forces the other side; bounds tightened under
  // BOTH assumptions are valid for the complementarity-feasible set and are
  // committed (this can derive finite bounds on otherwise unbounded duals).
  // numCommits reports how many bounds/fixings were committed.
  Result complementarityProbing(BeersInt& numCommits);

  // True if column is a member of a complementarity pair and so must be kept
  // (not substituted out or fixed) by presolve.
  bool isComplMember(BeersInt col) const {
    return !colComplMember.empty() && colComplMember[col];
  }

  // True if row is the primal side of a row-based complementarity pair and so
  // must be kept (not removed or used as a substitution row) by presolve.
  bool isComplRow(BeersInt row) const {
    return !rowComplMember.empty() && rowComplMember[row];
  }

  // dualFixing may fix `col` by locks even under complementarity
  // (bilevel_presolve_compl_dual_fixing): no pair member, in no pair row.
  bool complDualFixExempt(BeersInt col) const;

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
  // working on solved pairs.  Getting that distinction wrong is not
  // hypothetical -- backlog 1.3 was a row-deleting path that had NEITHER
  // test, was wrongly refuted on a single-mode measurement, and turned out to
  // remove 31 model relaxations under -r mip-lp once guarded.  Use this
  // predicate at any new site that removes a row, so "which deleting paths
  // are guarded?" is one grep rather than an audit.
  bool complDeletionRelaxesModel(BeersInt row) const {
    return isComplRow(row) &&
           !(rowComplDual[row] >= 0 &&
             model->col_upper_[rowComplDual[row]] <= primal_feastol);
  }

  // True if the model carries complementarity pairs.  In that case the LP
  // relaxation omits complementarity (enforced later by branching), so the
  // LP optimum is not the problem being solved and *dual* presolve reductions
  // (dual fixing, dominated/forcing columns, dual-implied bound tightening)
  // are unsound: they may fix variables off the value the true optimum needs.
  // Only primal reductions (bound tightening, redundant rows) remain valid.
  bool hasComplementarity() const {
    return model != nullptr && (!model->bilevel_.pairs.empty() ||
                                !model->bilevel_.row_pairs.empty());
  }

  // Capacity-cut guard (issue #182): true on the main MIP of a model whose
  // capacity-cut links are published; there is no switch.
  // The lazy capacity cuts are valid only at one representative optimal
  // follower dual, so a reduction that keeps only SOME optimal points by an
  // objective or dual argument could keep none at which the cuts hold.  The
  // guard switches off the reductions of HPresolve whose composition with
  // the cuts is not shown safe (the dual reductions that dualReductionsBanned()
  // gates, the dominance cases of the parallel columns, the dual detection
  // of implied integers, the objective-based fixing of any column but
  // an untransformed primal one, and, since issue #417, the C5 redundant-pair
  // release in complRedundancyRelease).  The reductions valid for every feasible
  // point and the lock-based fixing of untransformed primal columns stay.
  // Lifting for probing (mip_lifting_for_probing >= 0, off by default) is
  // neither switched off nor covered.  Proof, under the assumptions stated
  // there: docs/sd_capacity_bound.md, "The capacity cut composed with HiGHS
  // reductions".
  bool capacityGuard() const;

  // The blanket ban of dual (existence-based) reductions: under
  // complementarity (see hasComplementarity()) and under the capacity guard.
  bool dualReductionsBanned() const {
    return hasComplementarity() || capacityGuard();
  }

  // Under the capacity guard: the objective-based fixing (lock-based dual
  // fixing, empty column) of `col`, a column of the current model, is
  // refused unless it is an untransformed primal column.
  bool capacityGuardKeepsCol(const BeersPostsolveStack& postsolve_stack,
                             BeersInt col) const;

  Result presolve(BeersPostsolveStack& postsolve_stack);

  Result removeSlacks(BeersPostsolveStack& postsolve_stack);

  // Stops at the time limit, and in a sub-MIP that the asynchronous tree
  // runs inline once the tree's stop flag is set (treeStopped).
  Result checkTimeLimit();

  // The presolve of a MIP that watches the tree's stop flag
  // (BeersMipSolver::tree_stop, a guessed-cutoff sub-MIP call) and the flag
  // is set.
  bool treeStopped() const;

  // The time-limit check of a loop whose iterations can be long without a
  // reduction, for which checkLimits (once per 1024 reductions) reads the
  // clock too rarely (issue #131).  Reads it when iteration & (interval - 1)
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

  Result checkLimits(BeersPostsolveStack& postsolve_stack);

  void storeCurrentProblemSize();

  double problemSizeReduction() const;

  void computeColBounds(BeersInt col, BeersInt boundCol = -1,
                        double boundColValue = -kBeersInf,
                        BeersInt boundColCoeffPattern = 0,
                        double* lowerBound = nullptr,
                        double* upperBound = nullptr,
                        double* worstCaseLowerBound = nullptr,
                        double* worstCaseUpperBound = nullptr);

  template <typename storageFormat>
  BeersCDouble computeDynamism(const BeersMatrixSlice<storageFormat>& vector);

  bool silentLog() const;

  // Deterministic work counter: matrix entries inserted into or removed
  // from the row and column structures (link / unlink), the loading
  // included.  Only ever added to; no reduction reads it.  A finite
  // matrix_edit_limit_ stops the run (Result::kStopped, as the reduction
  // limit does) at the next limit check past it.
  double matrix_edits_ = 0.0;
  double matrix_edit_limit_ = kBeersInf;
  // Set when checkTimeLimit stopped the run (time limit or tree stop).
  bool time_limit_stopped_ = false;
  // Set while finaliseProbing applies what the enumeration found before a
  // time-limit stop (issue #153).  checkLimits then does not read the clock,
  // which is past the limit, so every fixing and substitution of the
  // finished rows reaches the model; the reduction and work limits still
  // apply.
  bool finishing_after_time_stop_ = false;

 public:
  double matrixEdits() const { return matrix_edits_; }
  void setMatrixEditLimit(double limit) { matrix_edit_limit_ = limit; }

  // for LP presolve
  bool okSetInput(BeersLp& model_, const BeersOptions& options_,
                  const BeersInt presolve_reduction_limit,
                  BeersTimer* timer = nullptr);

  // for MIP presolve
  bool okSetInput(BeersMipSolver& mipsolver,
                  const BeersInt presolve_reduction_limit);

  BeersInt numNonzeros() const { return int(Avalue.size() - freeslots.size()); }

  // The nonzeros of a row, for checks of a single rule from outside.
  void getRowEntries(BeersInt row, std::vector<BeersInt>& index,
                     std::vector<double>& value) const {
    index.clear();
    value.clear();
    for (const BeersSliceNonzero& nz : getRowVector(row)) {
      index.push_back(nz.index());
      value.push_back(nz.value());
    }
  }

  Result shrinkProblem(BeersPostsolveStack& postsolve_stack);

  void addToMatrix(const BeersInt row, const BeersInt col, const double val);

  Result prepareProbing(BeersPostsolveStack& postsolve_stack, bool& firstCall);

  Result finaliseProbing(BeersPostsolveStack& postsolve_stack, bool firstCall,
                         BeersInt& numVarsFixed, BeersInt& numBndsTightened,
                         BeersInt& numVarsSubstituted,
                         BeersInt& liftedNonZeros);

  std::pair<int64_t, BeersInt> computeProbingScore(BeersInt col) const;

  Result runProbing(BeersPostsolveStack& postsolve_stack);

  Result liftingForProbing(BeersPostsolveStack& postsolve_stack);

  Result dominatedColumns(BeersPostsolveStack& postsolve_stack);

  Result doubletonEq(BeersPostsolveStack& postsolve_stack, BeersInt row,
                     BeersPostsolveStack::RowType rowType);

  Result singletonRow(BeersPostsolveStack& postsolve_stack, BeersInt row);

  Result emptyCol(BeersPostsolveStack& postsolve_stack, BeersInt col);

  Result singletonCol(BeersPostsolveStack& postsolve_stack, BeersInt col);

  void substituteFreeCol(BeersPostsolveStack& postsolve_stack, BeersInt row,
                         BeersInt col, bool relaxRowDualBounds = false);

  Result rowPresolve(BeersPostsolveStack& postsolve_stack, BeersInt row);

  Result colPresolve(BeersPostsolveStack& postsolve_stack, BeersInt col);

  Result detectDominatedCol(BeersPostsolveStack& postsolve_stack, BeersInt col,
                            bool handleSingletonRows = true);

  void computeLocks(
      BeersInt col, bool considerObjective,
      std::function<bool(BeersInt, bool, bool)> lockCallback) const;

  Result dualFixing(BeersPostsolveStack& postsolve_stack, BeersInt col);

  Result singletonColStuffing(BeersPostsolveStack& postsolve_stack,
                              BeersInt col);

  Result enumerateSolutions(BeersPostsolveStack& postsolve_stack);

  double computeImpliedLowerBound(BeersInt col, BeersInt boundCol = -1,
                                  double boundColValue = kBeersInf,
                                  BeersInt boundColCoeffPattern = 0);

  double computeImpliedUpperBound(BeersInt col, BeersInt boundCol = -1,
                                  double boundColValue = kBeersInf,
                                  BeersInt boundColCoeffPattern = 0);

  double computeWorstCaseLowerBound(BeersInt col, BeersInt boundCol = -1,
                                    double boundColValue = kBeersInf,
                                    BeersInt boundColCoeffPattern = 0);

  double computeWorstCaseUpperBound(BeersInt col, BeersInt boundCol = -1,
                                    double boundColValue = kBeersInf,
                                    BeersInt boundColCoeffPattern = 0);

  Result checkOriginalModelBounds();

  Result initialRowAndColPresolve(BeersPostsolveStack& postsolve_stack);

  BeersModelStatus run(BeersPostsolveStack& postsolve_stack);

  void substitute(BeersInt substcol, BeersInt staycol, double offset,
                  double scale);

  void removeFixedCol(BeersInt col);

  void removeFixedCol(BeersInt col, double fixval);

  void removeRow(BeersInt row);

  Result removeDependentEquations(BeersPostsolveStack& postsolve_stack);

  Result removeDependentFreeCols(BeersPostsolveStack& postsolve_stack);

  Result aggregator(BeersPostsolveStack& postsolve_stack);

  Result removeRowSingletons(BeersPostsolveStack& postsolve_stack);

  Result presolveColSingletons(BeersPostsolveStack& postsolve_stack);

  Result presolveChangedRows(BeersPostsolveStack& postsolve_stack);

  Result presolveChangedCols(BeersPostsolveStack& postsolve_stack);

  Result removeDoubletonEquations(BeersPostsolveStack& postsolve_stack);

  Result strengthenInequalities(BeersPostsolveStack& postsolve_stack,
                                BeersInt& num_strenghtened);

  Result detectImpliedIntegers();

  Result detectParallelRowsAndCols(BeersPostsolveStack& postsolve_stack);

  template <typename RowStorageFormat>
  Result equalityRowAddition(BeersPostsolveStack& postsolve_stack,
                             BeersInt stayrow, BeersInt removerow, double scale,
                             const BeersMatrixSlice<RowStorageFormat>& vector);

  void extractVarBounds(BeersInt row);

  Result sparsify(BeersPostsolveStack& postsolve_stack);

  void setRelaxedImpliedBounds();

  const BeersPresolveLog& getPresolveLog() const {
    return analysis_.presolve_log_;
  }

  BeersPresolveStatus getPresolveStatus() const { return presolve_status_; }

  bool zeroRowActivityFeasible() const;

  BeersInt debugGetCheckCol() const;
  BeersInt debugGetCheckRow() const;

  Result presolveRuleTest(BeersPostsolveStack& postsolve_stack);
  Result presolveRuleTestColStuffing(BeersPostsolveStack& postsolve_stack);
};

}  // namespace presolve
#endif
