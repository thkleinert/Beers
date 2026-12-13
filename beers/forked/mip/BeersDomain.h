/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/BeersDomain.h; modified for Beers.
#ifndef BEERS_DOMAIN_H_
#define BEERS_DOMAIN_H_

#include <algorithm>
#include <cstdint>
#include <deque>
#include <functional>
#include <memory>
#include <set>
#include <vector>

#include "BeersPseudocost.h"
#include "mip/BeersDomainChange.h"
#include "mip/BeersMipSolver.h"
#include "util/BeersCDouble.h"
#include "util/BeersRbTree.h"

class BeersCutPool;
class BeersConflictPool;
class BeersObjectiveFunction;

class BeersDomain {
 public:
  struct Reason {
    BeersInt type;
    BeersInt index;

    enum {
      kBranching = -1,
      kUnknown = -2,
      kModelRowUpper = -3,
      kModelRowLower = -4,
      kCliqueTable = -5,
      kConflictingBounds = -6,
      kObjective = -7,
    };
    static Reason branching() { return Reason{kBranching, 0}; }
    static Reason unspecified() { return Reason{kUnknown, 0}; }
    static Reason cliqueTable(BeersInt col, BeersInt val) {
      return Reason{kCliqueTable, 2 * col + val};
    }
    static Reason modelRowUpper(BeersInt row) {
      return Reason{kModelRowUpper, row};
    }
    static Reason modelRowLower(BeersInt row) {
      return Reason{kModelRowLower, row};
    }
    static Reason cut(BeersInt cutpool, BeersInt cut) {
      return Reason{cutpool, cut};
    }
    static Reason conflictingBounds(BeersInt pos) {
      return Reason{kConflictingBounds, pos};
    }
    static Reason objective() { return Reason{kObjective, 0}; }
  };

  class ConflictSet {
    friend class BeersDomain;
    BeersDomain& localdom;
    const BeersDomain& globaldom;

   public:
    struct LocalDomChg {
      BeersInt pos;
      mutable BeersDomainChange domchg;

      bool operator<(const LocalDomChg& other) const { return pos < other.pos; }
    };

    ConflictSet(BeersDomain& localdom, const BeersDomain& globaldom);

    void conflictAnalysis(BeersConflictPool& conflictPool,
                          BeersPseudocost& pseudocost);
    void conflictAnalysis(const BeersInt* proofinds, const double* proofvals,
                          BeersInt prooflen, double proofrhs,
                          BeersConflictPool& conflictPool,
                          BeersPseudocost& pseudocost);

   private:
    std::set<LocalDomChg> reasonSideFrontier;
    std::set<LocalDomChg> reconvergenceFrontier;
    std::vector<std::set<LocalDomChg>::iterator> resolveQueue;
    std::vector<LocalDomChg> resolvedDomainChanges;

    struct ResolveCandidate {
      double delta;
      double baseBound;
      double prio;
      BeersInt boundPos;
      BeersInt valuePos;

      bool operator<(const ResolveCandidate& other) const {
        if (prio > other.prio) return true;
        if (other.prio > prio) return false;

        return boundPos < other.boundPos;
      }
    };

    std::vector<ResolveCandidate> resolveBuffer;

    void pushQueue(std::set<LocalDomChg>::iterator domchgPos);
    std::set<LocalDomChg>::iterator popQueue();
    void clearQueue();
    BeersInt queueSize() const;
    bool resolvable(BeersInt domChgPos) const;

    static std::pair<std::set<LocalDomChg>::iterator, bool> insertIntoFrontier(
        std::set<LocalDomChg>& frontier, const LocalDomChg& locdomchg);

    BeersInt resolveDepth(std::set<LocalDomChg>& frontier, BeersInt depthLevel,
                          BeersInt stopSize, BeersPseudocost& pseudocost,
                          BeersInt minResolve = 0,
                          bool increaseConflictScore = false);

    BeersInt computeCuts(BeersInt depthLevel, BeersConflictPool& conflictPool,
                         BeersPseudocost& pseudocost);

    bool explainInfeasibility();

    bool explainInfeasibilityConflict(const BeersDomainChange* conflict,
                                      BeersInt len);

    bool explainInfeasibilityLeq(const BeersInt* inds, const double* vals,
                                 BeersInt len, double rhs, double minActivity);

    bool explainInfeasibilityGeq(const BeersInt* inds, const double* vals,
                                 BeersInt len, double rhs, double maxActivity);

    bool explainBoundChange(const std::set<LocalDomChg>& currentFrontier,
                            LocalDomChg domchg);

    // bool explainBoundChange(BeersInt pos) {
    //   return explainBoundChange(LocalDomChg{pos,
    //   localdom.domchgstack_[pos]});
    // }

    bool explainBoundChangeConflict(const LocalDomChg& domchg,
                                    const BeersDomainChange* conflict,
                                    BeersInt len);

    bool explainBoundChangeLeq(const std::set<LocalDomChg>& currentFrontier,
                               const LocalDomChg& domChg, const BeersInt* inds,
                               const double* vals, BeersInt len, double rhs,
                               double minActivity);

    bool explainBoundChangeGeq(const std::set<LocalDomChg>& currentFrontier,
                               const LocalDomChg& domChg, const BeersInt* inds,
                               const double* vals, BeersInt len, double rhs,
                               double maxActivity);

    bool resolveLinearLeq(BeersCDouble M, double Mlower, const double* vals);

    bool resolveLinearGeq(BeersCDouble M, double Mupper, const double* vals);
  };

  struct CutpoolPropagation {
    BeersInt cutpoolindex;
    BeersDomain* domain;
    BeersCutPool* cutpool;
    std::vector<BeersCDouble> activitycuts_;
    std::vector<BeersInt> activitycutsinf_;
    std::vector<uint8_t> propagatecutflags_;
    std::vector<BeersInt> propagatecutinds_;
    std::vector<double> capacityThreshold_;

    CutpoolPropagation(BeersInt cutpoolindex, BeersDomain* domain,
                       BeersCutPool& cutpool);

    CutpoolPropagation(const CutpoolPropagation& other);

    CutpoolPropagation& operator=(const CutpoolPropagation& other);

    ~CutpoolPropagation();

    void recomputeCapacityThreshold(BeersInt cut);

    void cutAdded(BeersInt cut, bool propagate);

    void cutDeleted(BeersInt cut, bool deletedOnlyForPropagation = false);

    void markPropagateCut(BeersInt cut);

    void updateActivityLbChange(BeersInt col, double oldbound, double newbound,
                                bool threshold, bool activity,
                                bool infeasdomain);

    void updateActivityUbChange(BeersInt col, double oldbound, double newbound,
                                bool threshold, bool activity,
                                bool infeasdomain);
  };

  struct ConflictPoolPropagation {
    BeersInt conflictpoolindex;
    BeersDomain* domain;
    BeersConflictPool* conflictpool_;
    std::vector<BeersInt> colLowerWatched_;
    std::vector<BeersInt> colUpperWatched_;
    std::vector<uint8_t> conflictFlag_;
    std::vector<BeersInt> propagateConflictInds_;

    struct WatchedLiteral {
      BeersDomainChange domchg = {0.0, -1, BeersBoundType::kLower};
      BeersInt prev = -1;
      BeersInt next = -1;
    };

    std::vector<WatchedLiteral> watchedLiterals_;

    ConflictPoolPropagation(BeersInt conflictpoolindex, BeersDomain* domain,
                            BeersConflictPool& cutpool);

    ConflictPoolPropagation(const ConflictPoolPropagation& other);

    ConflictPoolPropagation& operator=(const ConflictPoolPropagation& other);

    ~ConflictPoolPropagation();

    void linkWatchedLiteral(BeersInt linkPos);

    void unlinkWatchedLiteral(BeersInt linkPos);

    void conflictAdded(BeersInt conflict);

    void conflictDeleted(BeersInt conflict);

    void markPropagateConflict(BeersInt conflict);

    void updateActivityLbChange(BeersInt col, double oldbound, double newbound);

    void updateActivityUbChange(BeersInt col, double oldbound, double newbound);

    void propagateConflict(BeersInt conflict);
  };

 private:
  struct ObjectivePropagation {
    BeersDomain* domain = nullptr;
    const BeersObjectiveFunction* objFunc;
    const double* cost;
    BeersCDouble objectiveLower;
    BeersInt numInfObjLower;
    double capacityThreshold;
    bool isPropagated;

    struct ObjectiveContribution {
      double contribution;
      BeersInt col;
      BeersInt partition;
      beers::RbTreeLinks<BeersInt> links;
    };

    class ObjectiveContributionTree;

    std::vector<ObjectiveContribution> objectiveLowerContributions;
    std::vector<std::pair<BeersInt, BeersInt>> contributionPartitionSets;
    std::vector<double> propagationConsBuffer;
    struct PartitionCliqueData {
      double multiplier;
      BeersInt rhs;
      bool changed;
    };

    std::vector<PartitionCliqueData> partitionCliqueData;

    ObjectivePropagation() {
      objFunc = nullptr;
      cost = nullptr;
      objectiveLower = 0.0;
      numInfObjLower = 0;
      capacityThreshold = 0.0;
      isPropagated = false;
    }
    ObjectivePropagation(BeersDomain* domain);

    bool isActive() const { return domain != nullptr; }

    // Both activity updates below are no-ops for a column without objective
    // coefficient; the domain's updates skip the call for those.
    bool hasCost(BeersInt col) const { return cost[col] != 0.0; }

    void updateActivityLbChange(BeersInt col, double oldbound, double newbound);

    void updateActivityUbChange(BeersInt col, double oldbound, double newbound);

    bool shouldBePropagated() const;

    void propagate();

    void debugCheckObjectiveLower() const;

    // construct the proot constraint at the time when the domain change stack
    // had the given size
    void getPropagationConstraint(BeersInt domchgStackSize, const double*& vals,
                                  const BeersInt*& inds, BeersInt& len,
                                  double& rhs, BeersInt domchgCol = -1);

   private:
    void recomputeCapacityThreshold();
  };

  std::vector<uint8_t> changedcolsflags_;
  std::vector<BeersInt> changedcols_;

  // Rows whose node-local bounds were tightened by row-active complementarity
  // branching, pending flush to the LP relaxation.  Mirrors changedcols_.
  std::vector<uint8_t> changedrowsflags_;
  std::vector<BeersInt> changedrows_;

  std::vector<std::pair<BeersInt, BeersInt>> propRowNumChangedBounds_;
  // Reusable scratch for propagate()'s deduced bound changes; grows only.
  // Per-object so each concurrent private domain copy has its own.
  std::vector<BeersDomainChange> changedboundbuf_;
  // see setPropagateRoundLimit; never copied (a copy propagates fully)
  BeersInt propagateRoundLimit_ = -1;

  std::vector<BeersDomainChange> domchgstack_;
  std::vector<Reason> domchgreason_;
  std::vector<std::pair<double, BeersInt>> prevboundval_;
  // Per stack entry: kDomchgSuperseded once a later entry changes the same
  // column (row) side, i.e. the entry is no longer its side's current
  // position; kDomchgBranchChain when the entry or an earlier change of its
  // side on the stack is a branching.  Set on push, the superseded bit
  // cleared again when the later entry is backtracked; they answer
  // getReducedDomainChangeStack's two questions per entry without the
  // per-side positions and the walks along prevboundval_.
  static constexpr uint8_t kDomchgSuperseded = 1;
  static constexpr uint8_t kDomchgBranchChain = 2;
  std::vector<uint8_t> domchgflags_;
  // The smallest stack length since the last takeStackFloor (never copied):
  // the entries below it are the ones present then.
  BeersInt stackFloor_ = 0;
  void pushDomchgFlags(BeersInt prevPos, bool branching) {
    uint8_t flags = branching ? kDomchgBranchChain : 0;
    if (prevPos != -1) {
      flags |= domchgflags_[prevPos] & kDomchgBranchChain;
      domchgflags_[prevPos] |= kDomchgSuperseded;
    }
    domchgflags_.push_back(flags);
  }

  std::vector<BeersCDouble> activitymin_;
  std::vector<BeersCDouble> activitymax_;
  std::vector<BeersInt> activitymininf_;
  std::vector<BeersInt> activitymaxinf_;
  std::vector<double> capacityThreshold_;
  std::vector<uint8_t> propagateflags_;
  std::vector<BeersInt> propagateinds_;
  int64_t prop_work_ = 0;
  // entries of the model rows and cuts propagate() has scanned, and the
  // complementarity pairs it has examined (see getScanWork)
  int64_t prop_row_entries_ = 0;
  int64_t prop_pair_work_ = 0;
  ObjectivePropagation objProp_;

  BeersMipSolver* mipsolver;

 private:
  std::deque<CutpoolPropagation> cutpoolpropagation;
  std::deque<ConflictPoolPropagation> conflictPoolPropagation;

  bool infeasible_ = false;
  Reason infeasible_reason;
  BeersInt infeasible_pos;

  // markPropagate for a row whose queue flag is known to be clear; defined
  // (forced inline) in BeersDomain.cpp for the activity updates' loops.
  template <bool kMinActivityMoved>
  void markPropagateUnqueued(BeersInt row);

  void updateActivityLbChange(BeersInt col, double oldbound, double newbound);

  void updateActivityUbChange(BeersInt col, double oldbound, double newbound);

  void updateThresholdLbChange(BeersInt col, double newbound, double val,
                               double& threshold) const;

  void updateThresholdUbChange(BeersInt col, double newbound, double val,
                               double& threshold) const;

  void recomputeCapacityThreshold(BeersInt row);

  void updateRedundantRows(BeersInt row);

  // complmarks = false skips the complementarity dirty marks (backtrack()
  // for an entry whose marks are known to be set, see complMarksLivePos_)
  double doChangeBound(const BeersDomainChange& boundchg,
                       bool complmarks = true);
  // Row-active branching helpers (mirror the column path for row bounds).
  double doChangeRowBound(const BeersDomainChange& boundchg,
                          bool complmarks = true);
  void changeRowBound(BeersDomainChange boundchg, Reason reason);
  // Current node-local bound / stack position for a domain change that may
  // target a row (isRow) or a column.
  double curLower(const BeersDomainChange& c) const {
    return c.isRow ? row_lower_[c.column] : col_lower_[c.column];
  }
  double curUpper(const BeersDomainChange& c) const {
    return c.isRow ? row_upper_[c.column] : col_upper_[c.column];
  }
  BeersInt& lowerPosRef(const BeersDomainChange& c) {
    return c.isRow ? rowLowerPos_[c.column] : colLowerPos_[c.column];
  }
  BeersInt& upperPosRef(const BeersDomainChange& c) {
    return c.isRow ? rowUpperPos_[c.column] : colUpperPos_[c.column];
  }
  // The stack-position slot recording where this change's bound currently
  // comes from.  The ONE place the (isRow x boundtype) dispatch for stack
  // bookkeeping lives -- the setDomainChangeStack/backtrack loops must not
  // re-open-code it (they used to, four times).  Bound APPLICATION
  // dispatches separately, via changeBound -> changeRowBound.
  BeersInt& posSlot(const BeersDomainChange& c) {
    return c.boundtype == BeersBoundType::kLower ? lowerPosRef(c)
                                                 : upperPosRef(c);
  }

 public:
  // The stack position of the change's side's current bound (-1: global).
  BeersInt currentPosition(const BeersDomainChange& c) const {
    if (c.boundtype == BeersBoundType::kLower)
      return c.isRow ? rowLowerPos_[c.column] : colLowerPos_[c.column];
    return c.isRow ? rowUpperPos_[c.column] : colUpperPos_[c.column];
  }

 private:
  // True if any row-active branching change is on the domain-change stack.
  // Row literals cannot be represented in the column-literal conflict
  // machinery, so conflict analysis is skipped when one is present.
  bool stackHasRowChange() const {
    // Row changes only arise from row-pair branching; without registered
    // row pairs the answer is always false -- skip the O(stack) walk that
    // would otherwise run on every conflict-analysis call on plain MIPs.
    if (mipsolver->model_->bilevel_.row_pairs.empty()) return false;
    for (const BeersDomainChange& c : domchgstack_)
      if (c.isRow) return true;
    return false;
  }

  std::vector<BeersInt> colLowerPos_;
  std::vector<BeersInt> colUpperPos_;
  std::vector<BeersInt> rowLowerPos_;
  std::vector<BeersInt> rowUpperPos_;
  std::vector<BeersInt> branchPos_;
  BeersHashTable<BeersInt> redundantRows_;
  bool recordRedundantRows_ = false;

  // --- Dirty-set filtering for propagateComplementarity (column pairs) ---
  //
  // A column pair's rules read ONLY the four member bounds (plus per-pair
  // constants), and both rules are idempotent: after a pair is visited its
  // trigger condition is false, or re-firing it is a changeBound no-op.
  // Hence a pair whose members' bounds did not change since its last visit
  // cannot fire, and the per-round scan over ALL pairs (Theta(#pairs), 1.4M
  // on supportcase19_0_100) can be filtered to the pairs incident to bound
  // changes with bit-identical propagation behaviour.  doChangeBound is the
  // single writer of col_lower_/col_upper_ after construction (applies,
  // implications, backtracks, setDomainChangeStack all funnel through it),
  // so marking there covers tightenings AND backtrack restorations.
  //
  // Visitation-order equivalence with the unfiltered pass (required: the
  // domchgstack_ must come out bit-identical, or trees change): the dirty
  // pairs are processed in ascending pair index; a pair marked while the
  // sweep is at cursor k joins the SAME sweep if its index is > k (the full
  // pass would still reach it) and waits for the next call otherwise (the
  // full pass had already passed it).  Row pairs are NOT filtered: their
  // rules read incrementally-maintained row activities (any member column
  // of the row can re-arm them), and their count is orders of magnitude
  // smaller (132 vs 1.43M on supportcase19), so the full loop stays.
  //
  // All state is per-instance (worker-local domains propagate concurrently);
  // the immutable adjacency is shared across copies via shared_ptr.
  struct ComplPairAdjacency {
    // Signature of the pair data this adjacency was built from; checked on
    // every propagateComplementarity entry, rebuilt (+ full rescan) on any
    // mismatch (pairs remap / restart / presolve round).
    const void* pairs_data = nullptr;
    size_t num_pairs = 0;
    BeersInt num_col = 0;
    // col -> incident column-pair indices, CSR (a col is `first` of a few
    // pairs and `second` of at most one).
    std::vector<BeersInt> colStart;
    std::vector<BeersInt> colEntry;
    // Row pairs (2026-09-15): same scheme.  A row pair (row, lam) reads the
    // row's activity bounds (any member column of the row can move them),
    // lam's bounds and the row's own bounds, so it is marked from every
    // bound change of a member column, of lam, and of the row.
    const void* rp_data = nullptr;
    size_t num_row_pairs = 0;
    BeersInt num_row = 0;
    std::vector<BeersInt> rowStart, rowEntry;  // model row -> row-pair indices
    std::vector<BeersInt> lamStart, lamEntry;  // col -> row pairs where it is lam
    std::vector<uint8_t> colTouchesRowPair;    // col appears in a row with a pair
    // col -> the row pairs complMarkRowPairsForCol marks, in its order: the
    // pairs where col is lam, then the pairs of each row of col's column
    // (matrix order).  Built from the same matrix as colTouchesRowPair; a
    // row pair has one row, so the list has no repeats (the walk over
    // the column's rows was up to 16 % of the probe's apply + undo).
    std::vector<BeersInt> markStart, markEntry;
  };
  std::shared_ptr<const ComplPairAdjacency> complAdj_;
  std::vector<uint8_t> complPairDirty_;
  // Pairs to (re)examine on the next propagateComplementarity call.  May
  // contain entries whose flag was already consumed (harmless duplicates).
  std::vector<BeersInt> complDirtyPairs_;
  // Min-heap of pairs marked during the current sweep with index > cursor;
  // empty outside propagateComplementarity.
  std::vector<BeersInt> complInpassHeap_;
  // Sweep cursor: -1 outside the incremental sweep (all marks defer to the
  // next call), otherwise the pair index currently being processed.
  BeersInt complCursor_ = -1;
  // Examine every pair on the next call (construction, adjacency rebuild,
  // or an infeasibility-aborted full scan).
  bool complFullScan_ = true;
  // Row-pair mirror of the state above.
  std::vector<uint8_t> complRowPairDirty_;
  std::vector<BeersInt> complDirtyRowPairs_;
  std::vector<BeersInt> complRowInpassHeap_;
  BeersInt complRowCursor_ = -1;
  bool complRowFullScan_ = true;
  BeersInt stackWatchPos_ = -1;
  // Every stack entry at a position >= this was pushed after the last call
  // that could clear dirty flags (propagateComplementarity, an adjacency
  // rebuild): the marks its bound change made are all still set, so undoing
  // it would mark nothing new and backtrack() skips its marks.  Set to
  // the stack size when such a call returns; lowered with the stack when it
  // shrinks (whatever is pushed above the new top comes after that call).
  BeersInt complMarksLivePos_ = 0;

  // Anchored scans of long model rows.  A model row of at least
  // kAnchoredRowMinLen entries whose scanned sides each have exactly one
  // infinite contribution deduces only on those entries, yet propagate()
  // walked the whole row for them and for its capacity threshold (on
  // sp98ic_0_100 one 11405-entry row took 96 % of the lambda-probe's scanned
  // entries and never deduced anything).  For such a row the domain keeps,
  // per anchor state (stack size q, taken just below the last branching),
  // the row's capacity threshold, a witness column (an unfixed entry
  // attaining it), and its infinite contributions per side.  A later scan
  // at stack size T, with the stack never below q in between, differs from
  // the anchor state only in the columns of stack[q, T): the threshold is
  // the anchor's maximum extended by those entries (a maximum, so exact and
  // order-free, while the witness is not among them), and the single
  // infinite entry of each scanned side is found among the anchor's and
  // those entries and handed to propagateRowUpper / propagateRowLower as a
  // one-entry row, which runs that entry's code of the full scan.  Anything
  // else (no valid anchor, the witness changed, more than two infinite
  // entries at the anchor, a candidate count other than one, a delta walk
  // over a quarter of the row) scans the row in full and re-anchors it.
  struct AnchoredRow {
    BeersInt q = -1;        // anchor stack size; -1: no valid anchor
    double cap = 0.0;       // capacity threshold at the anchor state
    BeersInt witness = -1;  // column keeping cap exact; -1: no unfixed entry
    BeersInt ninfmin = 0;   // infinite contributions at q (3: more than 2)
    BeersInt ninfmax = 0;
    BeersInt infmincol[2] = {-1, -1};
    BeersInt infmaxcol[2] = {-1, -1};
    double infminval[2] = {0.0, 0.0};
    double infmaxval[2] = {0.0, 0.0};
  };
  static constexpr BeersInt kAnchoredRowMinLen = 1024;
  // per model row: index into anchoredRows_ or -1; built lazily, never
  // copied (a copy re-anchors)
  std::vector<BeersInt> anchoredRowId_;
  std::vector<AnchoredRow> anchoredRows_;
  // largest anchor among the valid ones (-1: none), for backtrack()
  BeersInt anchoredMaxQ_ = -1;
  // re-anchoring scratch: column -> slot in anchoredOv_ (or -1)
  std::vector<BeersInt> anchoredColSlot_;
  struct AnchoredOverride {
    BeersInt col;
    double lb, ub;
    bool lbset, ubset;
  };
  std::vector<AnchoredOverride> anchoredOv_;
  void anchoredRowsClear() {
    anchoredRowId_.clear();
    anchoredRows_.clear();
    anchoredMaxQ_ = -1;
  }
  // the stack was rewritten without restoring bounds: every anchor is void
  void anchoredRowsInvalidate() {
    for (AnchoredRow& a : anchoredRows_) a.q = -1;
    anchoredMaxQ_ = -1;
  }
  // the stack shrank to newsize: anchors above it are void
  void anchoredRowsBacktracked(BeersInt newsize) {
    if (anchoredMaxQ_ <= newsize) return;
    anchoredMaxQ_ = -1;
    for (AnchoredRow& a : anchoredRows_) {
      if (a.q > newsize) a.q = -1;
      anchoredMaxQ_ = std::max(anchoredMaxQ_, a.q);
    }
  }
  bool anchoredRowScan(BeersInt row, bool propRowBoth,
                       BeersDomainChange* boundchgs, BeersInt& nup,
                       BeersInt& nlo);
  // BEERS_PROP_ROW_ANCHOR_SHADOW: the lookup against a full scan of the row
  void anchoredRowShadowCheck(BeersInt row, bool upscan, bool loscan,
                              double cap, BeersInt ucol, BeersInt lcol) const;
  bool anchoredRowLookup(BeersInt row, const AnchoredRow& a, bool upscan,
                         bool loscan, double& cap, BeersInt& ucol,
                         double& uval, BeersInt& lcol, double& lval) const;
  void anchoredRowRebuild(BeersInt row, AnchoredRow& a);

  void complMarkRowPair(BeersInt p) {
    if (complRowPairDirty_[p]) return;
    complRowPairDirty_[p] = 1;
    if (complRowCursor_ >= 0 && p > complRowCursor_) {
      complRowInpassHeap_.push_back(p);
      std::push_heap(complRowInpassHeap_.begin(), complRowInpassHeap_.end(),
                     std::greater<BeersInt>());
    } else {
      complDirtyRowPairs_.push_back(p);
    }
  }
  // Mark the row pairs a column-bound change can re-arm (lam pairs of the
  // column + pairs of every row the column appears in) / a row-bound change
  // can re-arm (pairs of that row).  Defined in the .cpp (need the matrix).
  void complMarkRowPairsForCol(BeersInt col);
  void complMarkRowPairsForRow(BeersInt row);

  // Mark all column pairs incident to col; called from doChangeBound on any
  // actual column-bound mutation.
  void complMarkColDirty(BeersInt col) {
    if (!complAdj_) return;
    const ComplPairAdjacency& adj = *complAdj_;
    if (col < 0 || col >= adj.num_col) return;
    const BeersInt start = adj.colStart[col];
    const BeersInt end = adj.colStart[col + 1];
    for (BeersInt i = start; i < end; ++i) {
      const BeersInt p = adj.colEntry[i];
      if (complPairDirty_[p]) continue;
      complPairDirty_[p] = 1;
      if (complCursor_ >= 0 && p > complCursor_) {
        complInpassHeap_.push_back(p);
        std::push_heap(complInpassHeap_.begin(), complInpassHeap_.end(),
                       std::greater<BeersInt>());
      } else {
        complDirtyPairs_.push_back(p);
      }
    }
  }

  // Validate/rebuild the adjacency + dirty state against the model's current
  // pair vector.  Returns with complFullScan_ = true after any rebuild.
  void complEnsureAdjacency();

 public:
  std::vector<double> col_lower_;
  std::vector<double> col_upper_;
  // Node-local row bounds: start as the model's row bounds and are tightened by
  // row-active complementarity branching (one child forces a <= row to
  // equality).  Flushed to the LP relaxation alongside column bounds.
  std::vector<double> row_lower_;
  std::vector<double> row_upper_;

  BeersDomain(BeersMipSolver& mipsolver);

  BeersDomain(const BeersDomain& other)
      : changedcolsflags_(other.changedcolsflags_),
        changedcols_(other.changedcols_),
        changedrowsflags_(other.changedrowsflags_),
        changedrows_(other.changedrows_),
        domchgstack_(other.domchgstack_),
        domchgreason_(other.domchgreason_),
        prevboundval_(other.prevboundval_),
        domchgflags_(other.domchgflags_),
        activitymin_(other.activitymin_),
        activitymax_(other.activitymax_),
        activitymininf_(other.activitymininf_),
        activitymaxinf_(other.activitymaxinf_),
        capacityThreshold_(other.capacityThreshold_),
        propagateflags_(other.propagateflags_),
        propagateinds_(other.propagateinds_),
        objProp_(other.objProp_),
        mipsolver(other.mipsolver),
        cutpoolpropagation(other.cutpoolpropagation),
        conflictPoolPropagation(other.conflictPoolPropagation),
        infeasible_(other.infeasible_),
        infeasible_reason(other.infeasible_reason),
        infeasible_pos(other.infeasible_pos),
        colLowerPos_(other.colLowerPos_),
        colUpperPos_(other.colUpperPos_),
        rowLowerPos_(other.rowLowerPos_),
        rowUpperPos_(other.rowUpperPos_),
        branchPos_(other.branchPos_),
        complAdj_(other.complAdj_),
        complPairDirty_(other.complPairDirty_),
        complDirtyPairs_(other.complDirtyPairs_),
        complInpassHeap_(other.complInpassHeap_),
        complCursor_(other.complCursor_),
        complFullScan_(other.complFullScan_),
        complRowPairDirty_(other.complRowPairDirty_),
        complDirtyRowPairs_(other.complDirtyRowPairs_),
        complRowInpassHeap_(other.complRowInpassHeap_),
        complRowCursor_(other.complRowCursor_),
        complRowFullScan_(other.complRowFullScan_),
        complMarksLivePos_(other.complMarksLivePos_),
        col_lower_(other.col_lower_),
        col_upper_(other.col_upper_),
        row_lower_(other.row_lower_),
        row_upper_(other.row_upper_) {
    for (CutpoolPropagation& cutpoolprop : cutpoolpropagation)
      cutpoolprop.domain = this;
    for (ConflictPoolPropagation& conflictprop : conflictPoolPropagation)
      conflictprop.domain = this;
    if (objProp_.domain) objProp_.domain = this;
  }

  BeersDomain& operator=(const BeersDomain& other) {
    // a copied stack is a new one for the floor (takeStackFloor)
    stackFloor_ = 0;
    changedcolsflags_ = other.changedcolsflags_;
    changedcols_ = other.changedcols_;
    changedrowsflags_ = other.changedrowsflags_;
    changedrows_ = other.changedrows_;
    domchgstack_ = other.domchgstack_;
    domchgreason_ = other.domchgreason_;
    prevboundval_ = other.prevboundval_;
    domchgflags_ = other.domchgflags_;
    activitymin_ = other.activitymin_;
    activitymax_ = other.activitymax_;
    activitymininf_ = other.activitymininf_;
    activitymaxinf_ = other.activitymaxinf_;
    capacityThreshold_ = other.capacityThreshold_;
    propagateflags_ = other.propagateflags_;
    propagateinds_ = other.propagateinds_;
    objProp_ = other.objProp_;
    mipsolver = other.mipsolver;
    cutpoolpropagation = other.cutpoolpropagation;
    conflictPoolPropagation = other.conflictPoolPropagation;
    infeasible_ = other.infeasible_;
    infeasible_reason = other.infeasible_reason;
    colLowerPos_ = other.colLowerPos_;
    colUpperPos_ = other.colUpperPos_;
    rowLowerPos_ = other.rowLowerPos_;
    rowUpperPos_ = other.rowUpperPos_;
    branchPos_ = other.branchPos_;
    complAdj_ = other.complAdj_;
    complPairDirty_ = other.complPairDirty_;
    complDirtyPairs_ = other.complDirtyPairs_;
    complInpassHeap_ = other.complInpassHeap_;
    complCursor_ = other.complCursor_;
    complFullScan_ = other.complFullScan_;
    complRowPairDirty_ = other.complRowPairDirty_;
    complDirtyRowPairs_ = other.complDirtyRowPairs_;
    complRowInpassHeap_ = other.complRowInpassHeap_;
    complRowCursor_ = other.complRowCursor_;
    complRowFullScan_ = other.complRowFullScan_;
    stackWatchPos_ = -1;
    complMarksLivePos_ = other.complMarksLivePos_;
    anchoredRowsClear();
    col_lower_ = other.col_lower_;
    col_upper_ = other.col_upper_;
    row_lower_ = other.row_lower_;
    row_upper_ = other.row_upper_;
    for (CutpoolPropagation& cutpoolprop : cutpoolpropagation)
      cutpoolprop.domain = this;
    for (ConflictPoolPropagation& conflictprop : conflictPoolPropagation)
      conflictprop.domain = this;
    if (objProp_.domain) objProp_.domain = this;
    return *this;
  }

  void computeMinActivity(BeersInt start, BeersInt end, const BeersInt* ARindex,
                          const double* ARvalue, BeersInt& ninfmin,
                          BeersCDouble& activitymin) const;

  void computeMaxActivity(BeersInt start, BeersInt end, const BeersInt* ARindex,
                          const double* ARvalue, BeersInt& ninfmax,
                          BeersCDouble& activitymax) const;

  double adjustedUb(BeersInt col, BeersCDouble boundVal, bool& accept) const;

  double adjustedLb(BeersInt col, BeersCDouble boundVal, bool& accept) const;

  BeersInt propagateRowUpper(const BeersInt* Rindex, const double* Rvalue,
                             BeersInt Rlen, double Rupper,
                             const BeersCDouble& minactivity, BeersInt ninfmin,
                             BeersDomainChange* boundchgs,
                             double* capacity = nullptr) const;

  BeersInt propagateRowLower(const BeersInt* Rindex, const double* Rvalue,
                             BeersInt Rlen, double Rlower,
                             const BeersCDouble& maxactivity, BeersInt ninfmax,
                             BeersDomainChange* boundchgs,
                             double* capacity = nullptr) const;

  // propagateRowUpper and propagateRowLower of one row in
  // a single pass over its entries (ninfmin <= 1, ninfmax <= 1).  Writes the
  // upper side's deductions to boundchgs[0, nup) and the lower side's to
  // boundchgs[nup, nup + nlo), exactly what the two calls write; boundchgs
  // must hold 2 * Rlen entries.  capacity as for propagateRowUpper.
  void propagateRowBoth(const BeersInt* Rindex, const double* Rvalue,
                        BeersInt Rlen, double Rupper,
                        const BeersCDouble& minactivity, BeersInt ninfmin,
                        double Rlower, const BeersCDouble& maxactivity,
                        BeersInt ninfmax, BeersDomainChange* boundchgs,
                        BeersInt& nup, BeersInt& nlo, double* capacity) const;

  const std::vector<BeersInt>& getChangedCols() const { return changedcols_; }

  // Watch the current stack size: stackWatchIntact() stays true while
  // the stack never shrinks below it and is not rewritten, i.e. while the
  // domain is the watched state plus later stack entries, each of which
  // only tightens a bound.  One watch per domain (the lambda probe's).
  void watchStack() { stackWatchPos_ = domchgstack_.size(); }
  bool stackWatchIntact() const { return stackWatchPos_ >= 0; }

  // Rows whose node-local bounds changed since the last flush to the LP.
  const std::vector<BeersInt>& getChangedRows() const { return changedrows_; }

  void clearChangedRows() {
    for (BeersInt i : changedrows_) changedrowsflags_[i] = 0;
    changedrows_.clear();
  }

  // Puts every column and every row on the changed lists, so that the next
  // flush hands the whole domain over, not only its recent changes.
  void markAllChanged() {
    for (BeersInt i = 0; i != (BeersInt)changedcolsflags_.size(); ++i) {
      if (changedcolsflags_[i]) continue;
      changedcolsflags_[i] = 1;
      changedcols_.push_back(i);
    }
    const BeersInt num_row = (BeersInt)std::min(changedrowsflags_.size(),
                                                row_lower_.size());
    for (BeersInt i = 0; i != num_row; ++i) {
      if (changedrowsflags_[i]) continue;
      changedrowsflags_[i] = 1;
      changedrows_.push_back(i);
    }
  }

  // True if any row-active branching change is on the domain-change stack.
  // Callers that build conflicts/cuts from the domain must skip them: the
  // column-literal conflict machinery and dual proofs cannot represent a
  // node-local row-bound tightening, so the derived cut would be invalid.
  bool hasRowChangeOnStack() const { return stackHasRowChange(); }

  void addCutpool(BeersCutPool& cutpool);

  void addConflictPool(BeersConflictPool& conflictPool);

  // Sever this domain from every cut/conflict pool it propagates. Copying a
  // domain re-registers the copy with the SAME shared pools (see the
  // CutpoolPropagation/ConflictPoolPropagation copy constructors), so a copy
  // handed to another thread gets mutated by main-thread pool callbacks
  // (addCut/deleteCutNow/performAging iterate propagationDomains) -- a data
  // race. Call this on the copy, on the owning (main) thread, BEFORE handing
  // it over: the element destructors unregister here, and the detached domain
  // simply loses cut/conflict-row propagation (weaker bounds, never wrong
  // ones). Any stored domchg reasons referring to pool propagators must no
  // longer be reachable (probePass never backtracks past its own branching
  // marks, so the copied stack prefix is never popped).
  void detachFromPools() {
    cutpoolpropagation.clear();
    conflictPoolPropagation.clear();
  }

  void clearChangedCols() {
    for (BeersInt i : changedcols_) changedcolsflags_[i] = 0;
    changedcols_.clear();
  }

  void removeContinuousChangedCols() {
    // Mark each changed column: 1 = integral (keep), 2 = continuous (tentative remove).
    for (BeersInt i : changedcols_)
      changedcolsflags_[i] = mipsolver->isColIntegral(i) ? 1 : 2;

    // Protect complementarity pair columns: their branching bounds (fixing s_i or
    // λ_i to 0) are decisions on continuous variables that must reach the LP
    // solver.  Membership is read from the signature-checked pair adjacency
    // (O(#changedcols) instead of O(#pairs) per flush -- 1.43M pairs on
    // supportcase19); complEnsureAdjacency rebuilds it on any pair remap.
    if (!mipsolver->model_->bilevel_.pairs.empty()) {
      complEnsureAdjacency();
      const ComplPairAdjacency& adj = *complAdj_;
      for (BeersInt i : changedcols_)
        if (changedcolsflags_[i] == 2 && i < adj.num_col &&
            adj.colStart[i + 1] > adj.colStart[i])
          changedcolsflags_[i] = 1;
    }
    // Likewise protect the dual column of each row-based complementarity pair
    // (their count is tiny, so the direct loop stays).
    // The range check is defence in depth, in the same spirit as every other
    // row_pairs consumer (propagateComplementarity's `lam >= numCol` skip, the
    // probe's and the remap's index guards) -- but note it bounds by
    // changedcolsflags_.size(), NOT by numCol.  That is deliberate: this is a
    // heap-safety guard on THIS vector, and the domain's own size is the only
    // quantity that makes it safe if the two ever diverge.  It is also
    // partial by design -- changedcolsflags_[i] is still indexed unguarded
    // for i drawn from changedcols_ elsewhere in this function, where i comes
    // from the domain itself rather than from model_->bilevel_.
    // The presolve remap only ever emits
    // presolved-space columns and changedcolsflags_ is sized to numCol, so an
    // out-of-range dual column is not reachable today (instrumented over the
    // 434-instance curated set: 217 runs reach this loop, zero out-of-range
    // dual columns, zero flags/numCol size mismatches) -- but this is an
    // unguarded heap index in Release if that invariant ever slips.
    const BeersInt num_flags = (BeersInt)changedcolsflags_.size();
    for (const auto& pair : mipsolver->model_->bilevel_.row_pairs) {
      if (pair.second < 0 || pair.second >= num_flags) continue;
      if (changedcolsflags_[pair.second] == 2) changedcolsflags_[pair.second] = 1;
    }

    // Erase continuous non-protected cols and reset their flag to 0.
    changedcols_.erase(
        std::remove_if(changedcols_.begin(), changedcols_.end(),
                       [this](BeersInt i) {
                         if (changedcolsflags_[i] == 2) {
                           changedcolsflags_[i] = 0;
                           return true;
                         }
                         return false;
                       }),
        changedcols_.end());
  }

  void clearChangedCols(size_t start) {
    for (size_t i = start; i != changedcols_.size(); ++i)
      changedcolsflags_[changedcols_[i]] = 0;

    changedcols_.resize(start);
  }

  bool isChangedCol(BeersInt col) const { return changedcolsflags_[col] != 0; }

  void markPropagate(BeersInt row);

  bool isActive(const BeersDomainChange& domchg) const {
    return domchg.boundtype == BeersBoundType::kLower
               ? domchg.boundval <= col_lower_[domchg.column]
               : domchg.boundval >= col_upper_[domchg.column];
  }

  void markPropagateCut(Reason reason);

  void setupObjectivePropagation() { objProp_ = ObjectivePropagation(this); }

  void computeRowActivities();

  void markInfeasible(Reason reason = Reason::unspecified()) {
    infeasible_ = true;
    infeasible_pos = domchgstack_.size();
    infeasible_reason = reason;
  }

  bool infeasible() const { return infeasible_; }

  // Introspection of the infeasibility certificate: the Reason (its type
  // encodes the propagator, see Reason::kModelRow*/kCliqueTable/...) and
  // the domchg stack position it fired at.
  Reason infeasibleReason() const { return infeasible_reason; }
  BeersInt infeasiblePos() const { return infeasible_pos; }
  Reason domchgReason(BeersInt pos) const { return domchgreason_[pos]; }

  void changeBound(BeersDomainChange boundchg,
                   Reason reason = Reason::branching());

  void changeBound(BeersBoundType boundtype, BeersInt col, double boundval,
                   Reason reason = Reason::branching()) {
    changeBound({boundval, col, boundtype}, reason);
  }

  bool checkChangeBound(BeersBoundType boundtype, BeersInt col,
                        BeersCDouble boundval, Reason reason);

  void fixCol(BeersInt col, double val, Reason reason = Reason::unspecified()) {
    if (kAllowDeveloperAssert) {
      assert(infeasible_ == 0);
    }
    if (col_lower_[col] < val) {
      changeBound({val, col, BeersBoundType::kLower}, reason);
      if (infeasible_ == 0) propagate();
    }

    if (infeasible_ == 0 && col_upper_[col] > val)
      changeBound({val, col, BeersBoundType::kUpper}, reason);
  }

  void backtrackToGlobal();

  BeersDomainChange backtrack();

  const std::vector<BeersInt>& getBranchingPositions() const {
    return branchPos_;
  }

  const std::vector<std::pair<double, BeersInt>>& getPreviousBounds() const {
    return prevboundval_;
  }

  // whether stack entry pos or an earlier change of its side on the stack
  // is a branching (getReducedDomainChangeStack's branching positions)
  bool onBranchChain(BeersInt pos) const {
    return domchgflags_[pos] & kDomchgBranchChain;
  }
  // The smallest stack length since the previous call (0 the first time
  // and after the stack was replaced or copied): the stack below it is
  // unchanged since then.  Restarts the count at the current length.
  BeersInt takeStackFloor() {
    const BeersInt size = domchgstack_.size();
    const BeersInt floor = std::min(stackFloor_, size);
    stackFloor_ = size;
    return floor;
  }

  const std::vector<BeersDomainChange>& getDomainChangeStack() const {
    return domchgstack_;
  }

  const std::vector<Reason>& getDomainChangeReason() const {
    return domchgreason_;
  }

  double getObjectiveLowerBound() const {
    if (objProp_.isActive() && objProp_.numInfObjLower == 0)
      return double(objProp_.objectiveLower);

    return -kBeersInf;
  }

  void getCutoffConstraint(const double*& vals, const BeersInt*& inds,
                           BeersInt& len, double& rhs) {
    objProp_.getPropagationConstraint(domchgstack_.size(), vals, inds, len,
                                      rhs);
  }

  BeersInt getNumDomainChanges() const { return domchgstack_.size(); }
  // Deterministic propagation work meter over the domain's lifetime: rows
  // processed by propagate() plus matrix entries touched by the activity
  // updates of every bound change.  The probe's propagation-only sweep
  // budgets itself against it (wall clock would make its decision set
  // load-dependent; rows alone missed the per-change activity work that
  // dominates on wide models).
  int64_t getPropWork() const { return prop_work_; }
  // Propagation work in row entries: getPropWork plus the entries of every
  // model row and cut propagate() has scanned (getPropWork books a scanned
  // row as one unit whatever its length), with every complementarity pair
  // examined weighted as kScanWorkPerPair entries (a pair examination costs
  // ~7 entry scans: a fit of the probe's phase wall on 12 cells, 2026-11-15,
  // 53 vs 7.9 ns).  The lambda-probe's gates count it.
  static constexpr int64_t kScanWorkPerPair = 7;
  int64_t getScanWork() const {
    return prop_work_ + prop_row_entries_ +
           (kScanWorkPerPair - 1) * prop_pair_work_;
  }

  BeersInt getBranchDepth() const { return branchPos_.size(); }

  std::vector<BeersDomainChange> getReducedDomainChangeStack(
      std::vector<BeersInt>& branchingPositions) const {
    // sized exactly up front (the stack can be hundreds of times longer
    // than its reduction on wide models)
    const BeersInt stacksize = domchgstack_.size();
    BeersInt numkept = 0;
    for (BeersInt i = 0; i < stacksize; ++i)
      numkept += !(domchgflags_[i] & kDomchgSuperseded);
    std::vector<BeersDomainChange> reducedstack;
    reducedstack.reserve(numkept);
    branchingPositions.reserve(branchPos_.size());
    for (BeersInt i = 0; i < stacksize; ++i) {
      // keep only the tightest bound change for each variable/row: the entry
      // that is still its column (row) side's current position (rows are
      // tracked in rowLowerPos_/rowUpperPos_, columns in
      // colLowerPos_/colUpperPos_; see domchgflags_)
      const uint8_t flags = domchgflags_[i];
      if (flags & kDomchgSuperseded) continue;

      // a branching on this side anywhere down the entry's chain of earlier
      // changes makes it a branching position
      if (flags & kDomchgBranchChain)
        branchingPositions.push_back(reducedstack.size());

      reducedstack.push_back(domchgstack_[i]);
    }

    return reducedstack;
  }

  void setDomainChangeStack(const std::vector<BeersDomainChange>& domchgstack);

  void setDomainChangeStack(const std::vector<BeersDomainChange>& domchgstack,
                            const std::vector<BeersInt>& branchingPositions);

  bool propagate();

  // Complementarity propagation over the registered pairs, from the current
  // domain bounds: a side provably positive fixes the partner to zero; a
  // row-pair residual provably positive fixes the dual to zero; a dual
  // provably positive pins the row active.  Returns true if any bound
  // changed (the changes re-seed the propagation queues).  Called by
  // propagate() whenever the generic queues drain.
  bool propagateComplementarity();


  double getColLowerPos(BeersInt col, BeersInt stackpos, BeersInt& pos) const;

  double getColUpperPos(BeersInt col, BeersInt stackpos, BeersInt& pos) const;

  void conflictAnalysis(BeersConflictPool& conflictPool, BeersDomain& globaldom,
                        BeersPseudocost& pseudocost);

  void conflictAnalysis(const BeersInt* proofinds, const double* proofvals,
                        BeersInt prooflen, double proofrhs,
                        BeersConflictPool& conflictPool, BeersDomain& globaldom,
                        BeersPseudocost& pseudocost);

  void conflictAnalyzeReconvergence(const BeersDomainChange& domchg,
                                    const BeersInt* proofinds,
                                    const double* proofvals, BeersInt prooflen,
                                    double proofrhs,
                                    BeersConflictPool& conflictPool,
                                    BeersDomain& globaldom,
                                    BeersPseudocost& pseudocost);

  void tightenCoefficients(BeersInt* inds, double* vals, BeersInt len,
                           double& rhs) const;

  double getMinActivity(BeersInt row) const {
    return activitymininf_[row] == 0 ? double(activitymin_[row]) : -kBeersInf;
  }

  double getMaxActivity(BeersInt row) const {
    return activitymaxinf_[row] == 0 ? double(activitymax_[row]) : kBeersInf;
  }

  // Read-only: true when lowering col's upper bound to newub would make a
  // model row's activity bounds cross its bounds -- the test
  // updateActivityUbChange applies on the change itself, without making it.
  // Cut and conflict pool rows and the objective are not consulted.
  bool upperBoundChangeInfeasible(BeersInt col, double newub) const;

  // Probing: stop propagate() after this many rounds of its queue loop
  // (< 0, the default: run to the fixpoint).  The pending queues are kept, so
  // a later propagate() without the limit continues to the same fixpoint;
  // a probe that stops early drops them with clearPropagationQueues before
  // it backtracks, else every later call re-propagates their rows.
  void setPropagateRoundLimit(BeersInt rounds) {
    propagateRoundLimit_ = rounds;
  }
  // Drop the pending propagation queues (model rows, cut and conflict
  // pools) without propagating them.
  void clearPropagationQueues();

  double getMinCutActivity(const BeersCutPool& cutpool, BeersInt cut) const;

  bool isBinary(BeersInt col) const {
    return mipsolver->isColIntegral(col) && col_lower_[col] == 0.0 &&
           col_upper_[col] == 1.0;
  }

  bool isGlobalBinary(BeersInt col) const {
    return mipsolver->isColIntegral(col) &&
           mipsolver->model_->col_lower_[col] == 0.0 &&
           mipsolver->model_->col_upper_[col] == 1.0;
  }

  BeersVarType variableType(BeersInt col) const {
    return mipsolver->variableType(col);
  }

  bool isFixed(BeersInt col) const {
    return col_lower_[col] == col_upper_[col];
  }

  BeersDomainChange flip(const BeersDomainChange& domchg) const;

  double feastol() const;

  // A column's bound range for the capacity thresholds of propagation
  // (BeersDomain.cpp): infinite for a column with an infinite bound, else
  // the range less a margin (the tolerance for an integer column; for a
  // continuous one the larger of 30 % of the range and 1000 tolerances).
  double boundRange(double upper_bound, double lower_bound, double tolerance,
                    BeersVarType var_type) const;

  // Walk the prevboundval_ chain from pos to the first position whose
  // previous bound value is strictly past the target in the given direction
  // (+1: walk while the previous lower bound is >= target, -1: walk while the
  // previous upper bound is <= target). Returns false if the chain ends.
  bool walkBoundChain(BeersInt& pos, double target, BeersInt direction) const {
    while (pos != -1 &&
           direction * prevboundval_[pos].first >= direction * target)
      pos = prevboundval_[pos].second;
    return pos != -1;
  }

  // Forwarder so BeersConflictPool can validate a clause as stored; the pool
  // has no route to the debug solution of its own.  Compiles away entirely
  // outside BEERS_DEBUGSOL builds.
  void debugCheckStoredConflict(const BeersDomainChange* entries, BeersInt len,
                                BeersInt numUnweakenedLeading = 0) const;

  BeersInt numModelNonzeros() const { return mipsolver->numNonzero(); }

  void clearRedundantRows() { redundantRows_.clear(); };

  const BeersHashTable<BeersInt>& getRedundantRows() const {
    return redundantRows_;
  };

  double getRedundantRowValue(BeersInt row) const;

  void setRecordRedundantRows(bool val) { recordRedundantRows_ = val; };

  bool isRedundantRow(BeersInt row) const;
};

#endif
