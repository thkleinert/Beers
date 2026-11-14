/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef HIGHS_NODE_QUEUE_H_
#define HIGHS_NODE_QUEUE_H_

#include <cassert>
#include <functional>
#include <queue>
#include <vector>

#include "lp_data/HConst.h"
#include "lp_iface/LpSolverTypes.h"
#include "mip/HighsDomainChange.h"
#include "util/HighsCDouble.h"
#include "util/HighsRbTree.h"

class HighsDomain;
class HighsLpRelaxation;

class HighsNodeQueue {
 public:
  // Open nodes by the bound one of their stacked domain changes puts on a
  // column side (lower side: a lower bound on the column, upper side: an
  // upper bound), one key per node and side -- a queued stack holds only the
  // last change of each column side.  A side keeps its keys unordered: an
  // insert is a push, an erase a swap-remove that fixes the moved key's
  // link, where an ordered (value, node) set paid a red-black-tree search
  // over nodes scattered on the heap for every key of every queued node
  // (hundreds to thousands per node on wide models).  No query depends on
  // the order of the keys: the global-bound prune collects node ids into an
  // ordered set, the counts are sizes, the extreme keys break value ties by
  // node as the ordered set did (this only shows for the sign of zero).
  // (The clique table's node prune, the one reader of the per-column node
  // sets in order, probed an empty range by construction and is gone.)
  // Per side the queue also keeps a
  // bound on the value at the prune end (lower side: >= every value, upper
  // side: <= every value; exact after a scan, widened by inserts, left
  // alone by erases) for the per-round prune's exit test, and the exact key
  // at the other end, which the global-bound deduction reads, rescanned
  // only after the key that held it was erased.  The deduction looks only
  // at the sides of one open node (a side with a key of every node is one
  // of them), and asks a side whose extreme is unknown first whether a key
  // sits at the global bound already, which a hint position answers in one
  // read: the extreme is rescanned only when it tightens the bound.
  struct BoundKey {
    double val;
    int64_t node;
    HighsInt link;  // index of the domain change in the node's stack
  };
  struct ExtremeKey {
    double val = 0.0;
    int64_t node = -1;
    bool valid = false;
  };

  struct OpenNode {
    std::vector<HighsDomainChange> domchgstack;
    std::vector<HighsInt> branchings;
    std::vector<HighsInt> domchglinks;  // position of each key in its side
    double lower_bound;
    double estimate;
    HighsInt depth;
    highs::RbTreeLinks<int64_t> lowerLinks;
    highs::RbTreeLinks<int64_t> hybridEstimLinks;
    // The state the parent's basis came from (LpSolverInterface::preferStart).
    LpStartTag start;

    OpenNode()
        : domchgstack(),
          branchings(),
          domchglinks(),
          lower_bound(-kHighsInf),
          estimate(-kHighsInf),
          depth(0),
          lowerLinks(),
          hybridEstimLinks() {}

    OpenNode(std::vector<HighsDomainChange>&& domchgstack,
             std::vector<HighsInt>&& branchings, double lower_bound,
             double estimate, HighsInt depth)
        : domchgstack(std::move(domchgstack)),
          branchings(std::move(branchings)),
          lower_bound(lower_bound),
          estimate(estimate),
          depth(depth),
          lowerLinks(),
          hybridEstimLinks() {}

    OpenNode& operator=(OpenNode&& other) = default;
    OpenNode(OpenNode&&) = default;

    OpenNode& operator=(const OpenNode& other) = delete;
    OpenNode(const OpenNode&) = delete;
  };

  void checkGlobalBounds(HighsInt col, double lb, double ub, double feastol,
                         HighsCDouble& treeweight);

 private:
  class NodeLowerRbTree;
  class NodeHybridEstimRbTree;
  class SuboptimalNodeRbTree;

  std::vector<OpenNode> nodes;
  // Total length of the domchgstacks of the linked nodes (see estimatedBytes).
  int64_t numDomchgs = 0;
  std::priority_queue<int64_t, std::vector<int64_t>, std::greater<int64_t>>
      freeslots;

  // per column: the keys of its lower and upper side
  std::vector<std::vector<BoundKey>> colLowerKeys;
  std::vector<std::vector<BoundKey>> colUpperKeys;
  // per column: >= every lower-side value / <= every upper-side value
  std::vector<double> colLowerPruneEnd;
  std::vector<double> colUpperPruneEnd;
  // per column: the smallest lower-side / largest upper-side (value, node)
  std::vector<ExtremeKey> colLowerMinKey;
  std::vector<ExtremeKey> colUpperMaxKey;
  // per column: where the last scan of sideHoldsBound found its key (a
  // position hint, whatever key sits there now)
  std::vector<HighsInt> colLowerHoldPos;
  std::vector<HighsInt> colUpperHoldPos;
  // scratch: the column sides the global-bound deduction looks at
  std::vector<HighsInt> deduceSides;
  int64_t lowerRoot = -1;
  int64_t lowerMin = -1;
  int64_t hybridEstimRoot = -1;
  int64_t hybridEstimMin = -1;
  int64_t suboptimalRoot = -1;
  int64_t suboptimalMin = -1;
  int64_t numSuboptimal = 0;
  double optimality_limit = kHighsInf;
  HighsInt numCol = 0;

  void link_estim(int64_t node);

  void unlink_estim(int64_t node);

  void link_lower(int64_t node);

  void unlink_lower(int64_t node);

  void link_suboptimal(int64_t node);

  void unlink_suboptimal(int64_t node);

  void link_domchgs(int64_t node);

  void unlink_domchgs(int64_t node);

  // insert (val, node) for the node's domain change `link` into a side
  void linkKey(std::vector<BoundKey>& keys, double& pruneEnd,
               ExtremeKey& extreme, bool upperSide, double val, int64_t node,
               HighsInt link);
  void unlinkKey(std::vector<BoundKey>& keys, double& pruneEnd,
                 ExtremeKey& extreme, bool upperSide, HighsInt pos);

  // the value of the smallest (upperSide: largest) (val, node) key of a
  // non-empty side
  static double extremeKeyValue(const std::vector<BoundKey>& keys,
                                ExtremeKey& extreme, bool upperSide);
  // whether a key of a non-empty side is at or below (upperSide: at or
  // above) bound, i.e. the side's extreme does not tighten the bound; if
  // not, the extreme is left known
  static bool sideHoldsBound(const std::vector<BoundKey>& keys,
                             ExtremeKey& extreme, HighsInt& holdPos,
                             bool upperSide, double bound);
  // the largest lower-side (upperSide: smallest upper-side) key value
  static double exactPruneEnd(const std::vector<BoundKey>& keys,
                              bool upperSide);
  // number of keys whose value is above (below) val
  static int64_t countAbove(const std::vector<BoundKey>& keys, double val);
  static int64_t countBelow(const std::vector<BoundKey>& keys, double val);

  double link(int64_t node);

  void unlink(int64_t node);
  void unlinkPruned(int64_t node);

 public:
  void setOptimalityLimit(double optimality_limit) {
    this->optimality_limit = optimality_limit;
  }

  double performBounding(double upper_limit);

  void setNumCol(HighsInt numcol);

  double emplaceNode(std::vector<HighsDomainChange>&& domchgs,
                     std::vector<HighsInt>&& branchings, double lower_bound,
                     double estimate, HighsInt depth,
                     LpStartTag start = LpStartTag());

  OpenNode&& popBestNode();

  OpenNode&& popBestBoundNode();

  int64_t numNodesUp(HighsInt col) const { return colLowerKeys[col].size(); }

  int64_t numNodesDown(HighsInt col) const {
    return colUpperKeys[col].size();
  }

  // open nodes whose lower bound on col is above val
  int64_t numNodesUp(HighsInt col, double val) const {
    assert(numCol > col);
    return countAbove(colLowerKeys[col], val);
  }

  // open nodes whose upper bound on col is below val
  int64_t numNodesDown(HighsInt col, double val) const {
    assert(numCol > col);
    return countBelow(colUpperKeys[col], val);
  }

  double pruneInfeasibleNodes(HighsDomain& globaldomain, double feastol);

  double pruneNode(int64_t nodeId);

  double getBestLowerBound() const;

  HighsInt getBestBoundDomchgStackSize() const;

  void clear();

  int64_t numNodes() const { return nodes.size() - freeslots.size(); }

  // Estimated heap bytes held by the open nodes: per stored domain change a
  // HighsDomainChange (16), its link (8) and the red-black-tree entry that
  // link_domchgs() allocated (48) when the keys lived in ordered sets, plus
  // one OpenNode slot and its vector headers per node.  Measured with massif
  // on a 112k-node tree (tree-25_3-3-3_002).  A key now takes a 24-byte slot
  // of its side's vector and a 4-byte link; the estimate is kept as
  // measured (an upper bound) so mip_max_tree_memory stops at the same
  // queue as before.  It depends only on queue contents, so a limit on it
  // is deterministic.  The slot is counted without its LpStartTag: the tag
  // is new with the pin engine, and without it the estimate
  // is the pre-engine one, so plain MIP stops at the same queue; the state
  // a tag keeps alive is the LP backend's (LpSolverInterface::retainedBytes,
  // added by HighsMipSolverData::memoryStop).
  double estimatedBytes() const {
    constexpr double kBytesPerDomchg = 72.0;
    constexpr double kBytesPerNode =
        double(sizeof(OpenNode) - sizeof(LpStartTag)) + 48.0;
    return kBytesPerDomchg * double(numDomchgs) +
           kBytesPerNode * double(numNodes());
  }

  int64_t numActiveNodes() const {
    return nodes.size() - freeslots.size() - numSuboptimal;
  }

  bool empty() const { return numActiveNodes() == 0; }
};

#endif
