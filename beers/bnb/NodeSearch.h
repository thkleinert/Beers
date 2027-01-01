// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsSearch.h; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_BNB_NODE_SEARCH_H_
#define BEERS_BNB_NODE_SEARCH_H_

#include <chrono>
#include <cstdint>
#include <memory>
#include <queue>
#include <vector>

#include "mip/HighsConflictPool.h"
#include "beers/bnb/DebugSolution.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/node/node_relaxation.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/TreeWorker.h"
#include "beers/bnb/NodeQueue.h"
#include "mip/HighsPseudocost.h"
#include "beers/bnb/CutSeparation.h"
#include "presolve/HighsSymmetry.h"
#include "util/HighsHash.h"

class BranchAndBound;
class TreeWorker;
class HighsImplications;
class HighsCliqueTable;
#include "beers/bnb/Forward.h"

class NodeSearch {
 public:
  TreeWorker& mipworker;

  const BranchAndBound& mipsolver;
  // The joint LP of the node relaxation (relaxation_->jointLp()), kept in
  // step with relaxation_ by setRelaxation.
  LpRelaxation* lp;
  VariableDomain localdom;
  HighsPseudocost& pseudocost;
  HighsRandom random;
  int64_t nnodes;
  int64_t nleaves;
  int64_t lpiterations;
  int64_t heurlpiterations;
  int64_t sblpiterations;
  double upper_limit;
  HighsCDouble treeweight;
  HighsInt depthoffset;
  bool inbranching;
  bool inheuristic;
  // See setStopAtWorkDeadline.
  bool stop_at_work_deadline_ = false;
  // MipSolutionSource of this search's incumbents while inheuristic.  Not
  // initialised here: the enum lives in BranchAndBoundData.h, which includes
  // THIS header, so the constant is not visible at this point.  Set to
  // kSolutionSourceHeuristic in the constructor.
  int heuristic_source;
  bool countTreeWeight;

 public:
  enum class ChildSelectionRule {
    kUp,
    kDown,
    kRootSol,
    kObj,
    kRandom,
    kBestCost,
    kWorstCost,
    kDisjunction,
    kHybridInferenceCost,
  };

  enum class NodeResult {
    kBoundExceeding,
    kDomainInfeasible,
    kLpInfeasible,
    kBranched,
    kSubOptimal,
    kOpen,
  };

 private:
  ChildSelectionRule childselrule;

  struct NodeData {
    double lower_bound;
    double estimate;
    double branching_point;
    // we store the lp objective separately to the lower bound since the lower
    // bound could be above the LP objective when cuts age out or below when the
    // LP is unscaled dual infeasible and it is not set. We still want to use
    // the objective for pseudocost updates and tiebreaking of best bound node
    // selection
    double lp_objective;
    double other_child_lb;
    beers::NodeStartHandle nodeStart;
    std::shared_ptr<const StabilizerOrbits> stabilizerOrbits;
    DomainChange branchingdecision;
    HighsInt domgchgStackPos;
    // For complementarity branching: index of the second (sibling) column to
    // fix in the second child (-1 for regular integer branching).
    HighsInt compl_sibling_col;
    // LP value of the sibling column at branch time (needed for pseudocost
    // update of the second child — branching_point would otherwise be 0.0
    // matching boundval, causing the observation to be skipped).
    double compl_sibling_branching_point;
    uint8_t skipDepthCount;
    uint8_t opensubtrees;
    // The start the open second child will ask for (keepStart at
    // branching; handed to the queued node, or released when popped).
    LpStartTag kept;

    NodeData(double parentlb = -kHighsInf, double parentestimate = -kHighsInf,
             beers::NodeStartHandle parentStart = {},
             std::shared_ptr<const StabilizerOrbits> stabilizerOrbits = nullptr)
        : lower_bound(parentlb),
          estimate(parentestimate),
          branching_point(0.0),
          lp_objective(-kHighsInf),
          other_child_lb(parentlb),
          nodeStart(std::move(parentStart)),
          stabilizerOrbits(std::move(stabilizerOrbits)),
          branchingdecision{0.0, -1, HighsBoundType::kLower},
          domgchgStackPos(-1),
          compl_sibling_col(-1),
          compl_sibling_branching_point(0.0),
          skipDepthCount(0),
          opensubtrees(2) {}
  };

  enum ReliableFlags {
    kUpReliable = 1,
    kDownReliable = 2,
    kReliable = kDownReliable | kUpReliable,
  };

  std::vector<double> subrootsol;
  std::vector<NodeData> nodestack;
  // What computes the relaxation of this search's nodes
  // (beers/node/node_relaxation.h).
  std::unique_ptr<beers::NodeRelaxation> relaxation_;
  // Node LP iteration count at the start of the current node's evaluation
  // (not reset by a lambda-probe re-evaluation); -1 before the first.
  int64_t nodeEvalIters0_ = -1;
  // lambda-side node probing (bilevel_lambda_probing): this search's skip
  // state, created by the constructor.
  std::unique_ptr<beers::bnb::LambdaProbeWorker> lambdaProbeWorker_;
  // Complementarity pair branching (beers/bnb/ComplementarityBranching.h):
  // this search's policy instance and candidate buffers, created on the
  // first pair branch.  shared_ptr only because the type is incomplete here.
  std::shared_ptr<beers::bnb::ComplBranchingState> complBranching_;
  // Pairs (PairValuation::numPairs() indices) violated in the ORIGINAL space
  // by the current node's LP point, filled by evaluateNode when a leaf that
  // passed the presolved complementarity test was rejected after postsolve.
  // complementarityBranch branches on them when every integer column is fixed
  // and the presolved test finds no candidate, so the leaf is not closed with
  // its point.
  std::vector<HighsInt> rejectedLeafPairs_;
  // Set by evaluateNode on a rejected leaf: the next evaluation of the same
  // node re-solves its LP once at a tighter primal feasibility tolerance.
  bool tightLeafRetry_ = false;
  // Branchings of this search on an integer column at a rejected leaf that
  // violates no pair (evaluateLeaf), and their limit.
  static constexpr HighsInt kMaxRejectedLeafSplits = 1000;
  HighsInt rejectedLeafSplits_ = 0;
  // Set by evaluateNode on an accepted leaf that cannot close its node
  // because its point does not attain the node's valid bound: branch()
  // recovers the node instead of branching on it.
  bool leafNeedsRecovery_ = false;
  // True while recoverWithJointRelaxation evaluates and branches the node.
  bool recoveryEvaluation_ = false;
  // One upper limit per node evaluation.  In the asynchronous
  // tree the shared limits another worker publishes are read once, at the
  // start of evaluateNode, and getUpperLimit / getOptimalityLimit use these
  // copies until it returns: the node's solve, its prune, its reductions
  // and its conflicts all see one limit.  This worker's own copies stay
  // live, so an incumbent the evaluation itself installs tightens every
  // later read at once.  Off at -j 1 and in the barrier loop, where the
  // limits cannot change from outside during an evaluation.
  bool evalLimitsPinned_ = false;
  double evalSharedUpperLimit_ = kHighsInf;
  double evalSharedOptimalityLimit_ = kHighsInf;

  // Engine side of complementarity pair branching, defined in
  // ComplementarityBranching.cpp.  complementarityBranch returns true
  // iff it pruned the node (`result` set); otherwise the node either carries
  // a pair branching decision or none was possible.
  bool complementarityBranch(NodeData& currnode, double childLb,
                             NodeResult& result);
  // A node without an LP verdict and without a violated pair: sets a pair
  // branching decision on the first pair whose two children both strictly
  // tighten the local domain, with no pseudocost observation.  Returns false
  // when no pair is left open.
  bool branchOnOpenPair(NodeData& currnode, double childLb);
  // Sets the pair branching decision of `pick` on the node (primal-tight
  // child first; openComplementaritySibling makes the dual-zero child).
  void applyPairBranching(NodeData& currnode,
                          const beers::bnb::ComplBranchCandidate& pick,
                          double childLb);
  // Turn a complementarity node's remaining child into the sibling child
  // (dual column fixed to 0).  Returns false for any other node.
  bool openComplementaritySibling(NodeData& currnode);
  // Rejected-leaf branching: filters rejectedLeafPairs_ in place
  // to pairs whose two children both strictly tighten the local domain at
  // the leaf point `sol`.
  void filterBranchableRejectedPairs(const std::vector<double>& sol);
  // The point a leaf claim may use: the outcome's own when its lambda is
  // joint feasible, else the point with its lambda re-derived at the fixed
  // primal part (completedLeaf_), or nullptr when no completion exists.
  // `objective` receives the returned point's objective.
  const std::vector<double>* completeLeafLambda(
      const beers::NodeSolveOutcome& outcome, double& objective);
  // Hands the local domain to the relaxation (syncDomain) and clears the
  // domain's changed-column and changed-row lists: the relaxation has seen
  // every bound in them.
  void syncRelaxation();
  // The all-fixed fresh LP of the node: model rows, local column and row
  // bounds.
  void loadNodeLp(LpRelaxation& lpCopy) const;
  // Recovery with a temporary default relaxation: evaluates (and, if it
  // stays open, branches) the node with a fresh joint LP.
  NodeResult recoverWithJointRelaxation();
  // The Beers steps of evaluateNode and branch, each called at its place
  // there (see their definitions).
  enum class PinRoundExit { kContinue, kPruned, kReevaluate };
  void tallyLambdaProbeLpWork(
      const beers::NodeSolveOutcome& outcome, bool lprobe_reeval,
      bool _lpp_stats, std::chrono::steady_clock::time_point _lpp_c0);
  PinRoundExit lambdaProbePinRound(const std::vector<double>& point,
                                   NodeData& currnode);
  void offerPairsOfUnansweredNode(const NodeData& currnode);
  // evaluateNode's upper limits (evalLimitsPinned_ and the shared copies):
  // the constructor keeps the caller's copies and, in the asynchronous tree,
  // reads the limits other workers publish once (pinSharedLimits); the
  // destructor gives the caller's copies back on every return.  A limit
  // another worker publishes meanwhile is looser than the live one at worst,
  // which only prunes less; this worker's own incumbents still tighten at
  // once (its copy stays live in getUpperLimit).  A re-evaluation (the
  // recursive calls of evaluateNode) reads the limits again.  -j 1 and the
  // barrier loop never read the copies (getUpperLimit returns before).
  struct EvalLimitPin {
    NodeSearch& search;
    const bool pinned;
    const double upper, optimality;
    explicit EvalLimitPin(NodeSearch& s)
        : search(s),
          pinned(s.evalLimitsPinned_),
          upper(s.evalSharedUpperLimit_),
          optimality(s.evalSharedOptimalityLimit_) {
      s.pinSharedLimits();
    }
    ~EvalLimitPin() {
      search.evalLimitsPinned_ = pinned;
      search.evalSharedUpperLimit_ = upper;
      search.evalSharedOptimalityLimit_ = optimality;
    }
  };
  void pinSharedLimits();
  // BEERS_NODE_PROFILE's whole-call wall of evaluateNode and branch: adds
  // the time from construction to destruction to `acc` when `on`, through
  // every return path.
  struct NodeProfileTimer {
    const bool on;
    const double t0;
    HighsTimer* const tmr;
    double* const acc;
    NodeProfileTimer(bool on_, HighsTimer& timer, double& acc_)
        : on(on_), t0(on_ ? timer.read() : 0.0), tmr(&timer), acc(&acc_) {}
    ~NodeProfileTimer() {
      if (on) *acc += tmr->read() - t0;
    }
  };
  const beers::NodeSolveOutcome& solveNodeRelaxation(bool tight_retry);
  // How evaluateNode goes on after a leaf (evaluateLeaf): the node stays
  // open, is closed as bound-exceeding, or is evaluated again at a tighter
  // tolerance.
  enum class LeafExit { kOpen, kClosed, kRetry };
  LeafExit evaluateLeaf(const beers::NodeSolveOutcome& outcome,
                        bool tight_retry);
  bool hasUnfixedIntegerColumn() const;
  bool integerColumnUnfixed(HighsInt col) const;
  bool closeOrRecoverUnbranched(NodeData& currnode, NodeResult& result);
  NodeResult closeUnsolvedFixedNode(NodeData& currnode, double childLb);
  void keepStartForChild(NodeData& currnode);
  // Lambda completion of leaf points (completeLeafLambda), created at its
  // first use: the elastic clean-up LP of this search.
  std::unique_ptr<beers::bnb::LambdaCleanupWorker> completionWorker_;
  std::vector<double> completedLeaf_;

 private:
  StabilizerOrbitWorkspace stabilizerOrbitWorkspace;
  HighsHashTable<HighsInt, int> reliableatnode;

  int branchingVarReliableAtNodeFlags(HighsInt col) const {
    auto it = reliableatnode.find(col);
    if (it == nullptr) return 0;
    return *it;
  }

  void markBranchingVarUpReliableAtNode(HighsInt col) {
    reliableatnode[col] |= kUpReliable;
  }

  void markBranchingVarDownReliableAtNode(HighsInt col) {
    reliableatnode[col] |= kDownReliable;
  }

  bool orbitsValidInChildNode(const DomainChange& branchChg) const;

 public:
  NodeSearch(TreeWorker& mipworker, HighsPseudocost& pseudocost);
  ~NodeSearch();

  double getCutoffBound() const;

  // Installs the node relaxation; `lp` follows its joint LP.
  void setRelaxation(std::unique_ptr<beers::NodeRelaxation> relaxation);

  // Installs the default node relaxation over `lp` (not owned).
  void setLpRelaxation(LpRelaxation* lp);

  beers::NodeRelaxation& relaxation() { return *relaxation_; }

  double checkSol(const std::vector<double>& sol, bool& integerfeasible) const;

  void createNewNode();

  void cutoffNode();

  void branchDownwards(HighsInt col, double newub, double branchpoint);

  void branchUpwards(HighsInt col, double newlb, double branchpoint);

  void setMinReliable(HighsInt minreliable);

  void setHeuristic(bool inheuristic) {
    this->inheuristic = inheuristic;
    if (inheuristic) childselrule = ChildSelectionRule::kHybridInferenceCost;
  }

  // dive() returns kOpen at a node whose LP stopped at the work deadline of
  // the search's LP (LpRelaxation::setWorkDeadline), instead of branching on
  // without a solution: the search of RENS on the leader part of a pair model.
  void setStopAtWorkDeadline(bool stop) { stop_at_work_deadline_ = stop; }

  // Which source letter this search's incumbents carry while inheuristic.
  // Default kSolutionSourceHeuristic ("H", the generic heuristic source); a
  // named bilevel lane that publishes through a dive sets its own
  // so the tree table and log parsers can attribute the point.  Only read on
  // the inheuristic branches -- a tree search keeps Branching/EvaluateNode.
  void setHeuristicSource(int source) { heuristic_source = source; }

  void addBoundExceedingConflict();

  // The node's domain, pools and limit for a conflict of the relaxation.
  beers::ConflictContext conflictContext();

  void resetLocalDomain();

  int64_t getHeuristicLpIterations() const;

  int64_t getTotalLpIterations() const;

  int64_t getLocalLpIterations() const;

  int64_t& getLocalNodes();

  int64_t& getLocalLeaves();

  int64_t getStrongBranchingLpIterations() const;

  bool hasNode() const { return !nodestack.empty(); }

  bool currentNodePruned() const { return nodestack.back().opensubtrees == 0; }

  double getCurrentEstimate() const { return nodestack.back().estimate; }

  double getCurrentLowerBound() const { return nodestack.back().lower_bound; }

  HighsInt getCurrentDepth() const { return nodestack.size() + depthoffset; }

  // With `abandoned` set (pair models), the limits are checked while the
  // stack is queued, and once one is hit the rest is dropped: `abandoned`
  // receives their count and the return value their smallest lower bound
  // (kHighsInf if nothing was dropped).  See abandonOpenNodes for why.
  double openNodesToQueue(NodeQueue& nodequeue,
                          int64_t* abandoned = nullptr);

  // Limit stop: drop the open subtrees on the node stack instead of queueing
  // them, and return the smallest lower bound among them (kHighsInf if none);
  // `num_open` receives their count.  See the definition for why.
  double abandonOpenNodes(int64_t& num_open);

  void currentNodeToQueue(NodeQueue& nodequeue);

  // Queue the node the local domain describes: the local stack goes into
  // the queue's path tree (queuePathCache_ remembers the segments of the
  // current stack).
  double queueLocalNode(NodeQueue& nodequeue, double lower_bound,
                        double estimate, HighsInt depth,
                        const LpStartTag& start);
  NodeQueue::PathCache queuePathCache_;
  // branchings of the local stack this search cannot backtrack: those of the
  // node it installed (NodeQueue::emplaceLocalNode's units)
  HighsInt queueFrozenBranchings_ = 0;

  void flushStatistics(BranchAndBound& mipsolver);

  void installNode(NodeQueue::OpenNode&& node);

  // The start tag of a node set aside with this start (its parent's): the
  // parent's kept tag when the node is the parent's second child, else a
  // new keep of the start's basis (none for a start without one).
  LpStartTag queuedStart(const beers::NodeStartHandle& start,
                         NodeData* parent);
  void releaseKept(NodeData& node);

  void addInfeasibleConflict();

  HighsInt selectBranchingCandidate(int64_t maxSbIters, double& downNodeLb,
                                    double& upNodeLb);

  const NodeData* getParentNodeData() const;

  NodeResult evaluateNode();

  NodeResult branch();

  /// backtrack one level in DFS manner
  bool backtrack(bool recoverBasis = true);

  /// backtrack an unspecified amount of depth level until the next
  /// node that seems worthwhile to continue the plunge. Put unpromising nodes
  /// to the node queue
  bool backtrackPlunge(NodeQueue& nodequeue);

  /// for heuristics. Will discard nodes above targetDepth regardless of their
  /// status
  bool backtrackUntilDepth(HighsInt targetDepth);

  void printDisplayLine(char first, bool header = false);

  NodeResult dive(int64_t nodeLim = std::numeric_limits<int64_t>::max());

  VariableDomain& getLocalDomain() { return localdom; }

  const VariableDomain& getLocalDomain() const { return localdom; }

  HighsPseudocost& getPseudoCost() { return pseudocost; }

  const HighsPseudocost& getPseudoCost() const { return pseudocost; }

  void solveDepthFirst(int64_t maxbacktracks = 1,
                       int64_t maxnodes = std::numeric_limits<int64_t>::max());

  double getFeasTol() const;
  double getUpperLimit() const;
  double getEpsilon() const;
  double getOptimalityLimit() const;

  const std::vector<double>& getRootLpSol() const;
  const std::vector<HighsInt>& getIntegralCols() const;

  VariableDomain& getDomain() const;
  HighsConflictPool& getConflictPool() const;
  HighsCutPool& getCutPool() const;

  const NodeQueue& getNodeQueue() const;

  bool checkLimits(int64_t nodeOffset = 0) const;

  bool checkLocalLimits() const;

  HighsSymmetries& getSymmetries() const;

  // `rejected`: see BranchAndBoundData::transformNewIntegerFeasibleSolution;
  // leaf_retried: see TreeWorker::addIncumbent.
  bool addIncumbent(const std::vector<double>& sol, double solobj,
                    const int solution_source,
                    const bool print_display_line = true,
                    bool* rejected = nullptr, bool leaf_retried = false);
};

#endif
