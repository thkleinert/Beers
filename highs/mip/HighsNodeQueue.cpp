/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsNodeQueue.h"

#include <algorithm>
#include <set>
#include <tuple>

#include "lp_data/HConst.h"
#include "mip/HighsDomain.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "util/HighsSplay.h"

#define ESTIMATE_WEIGHT .5
#define LOWERBOUND_WEIGHT .5

namespace highs {
template <>
struct RbTreeTraits<HighsNodeQueue::NodeLowerRbTree> {
  using KeyType = std::tuple<double, HighsInt, double, int64_t>;
  using LinkType = int64_t;
};

template <>
struct RbTreeTraits<HighsNodeQueue::NodeHybridEstimRbTree> {
  using KeyType = std::tuple<double, HighsInt, int64_t>;
  using LinkType = int64_t;
};

template <>
struct RbTreeTraits<HighsNodeQueue::SuboptimalNodeRbTree> {
  using KeyType = std::pair<double, int64_t>;
  using LinkType = int64_t;
};
}  // namespace highs

using namespace highs;

class HighsNodeQueue::NodeLowerRbTree : public CacheMinRbTree<NodeLowerRbTree> {
  HighsNodeQueue* nodeQueue;

 public:
  NodeLowerRbTree(HighsNodeQueue* nodeQueue)
      : CacheMinRbTree<NodeLowerRbTree>(nodeQueue->lowerRoot,
                                        nodeQueue->lowerMin),
        nodeQueue(nodeQueue) {}

  RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) {
    return nodeQueue->nodes[node].lowerLinks;
  }
  const RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) const {
    return nodeQueue->nodes[node].lowerLinks;
  }
  std::tuple<double, HighsInt, double, int64_t> getKey(int64_t node) const {
    return std::make_tuple(
        nodeQueue->nodes[node].lower_bound,
        static_cast<HighsInt>(nodeQueue->nodes[node].domchgstack.size()),
        nodeQueue->nodes[node].estimate, node);
  }
};

class HighsNodeQueue::NodeHybridEstimRbTree
    : public CacheMinRbTree<NodeHybridEstimRbTree> {
  HighsNodeQueue* nodeQueue;

 public:
  NodeHybridEstimRbTree(HighsNodeQueue* nodeQueue)
      : CacheMinRbTree<NodeHybridEstimRbTree>(nodeQueue->hybridEstimRoot,
                                              nodeQueue->hybridEstimMin),
        nodeQueue(nodeQueue) {}

  RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) {
    return nodeQueue->nodes[node].hybridEstimLinks;
  }
  const RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) const {
    return nodeQueue->nodes[node].hybridEstimLinks;
  }
  std::tuple<double, HighsInt, int64_t> getKey(int64_t node) const {
    constexpr double kLbWeight = 0.5;
    constexpr double kEstimWeight = 0.5;
    return std::make_tuple(kLbWeight * nodeQueue->nodes[node].lower_bound +
                               kEstimWeight * nodeQueue->nodes[node].estimate,
                           -HighsInt(nodeQueue->nodes[node].domchgstack.size()),
                           node);
  }
};

class HighsNodeQueue::SuboptimalNodeRbTree
    : public CacheMinRbTree<SuboptimalNodeRbTree> {
  HighsNodeQueue* nodeQueue;

 public:
  SuboptimalNodeRbTree(HighsNodeQueue* nodeQueue)
      : CacheMinRbTree<SuboptimalNodeRbTree>(nodeQueue->suboptimalRoot,
                                             nodeQueue->suboptimalMin),
        nodeQueue(nodeQueue) {}

  RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) {
    return nodeQueue->nodes[node].lowerLinks;
  }
  const RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) const {
    return nodeQueue->nodes[node].lowerLinks;
  }

  std::pair<double, int64_t> getKey(int64_t node) const {
    return std::make_pair(nodeQueue->nodes[node].lower_bound, node);
  }
};

void HighsNodeQueue::link_estim(int64_t node) {
  assert(node != -1);
  NodeHybridEstimRbTree rbTree(this);
  rbTree.link(node);
}

void HighsNodeQueue::unlink_estim(int64_t node) {
  assert(node != -1);
  NodeHybridEstimRbTree rbTree(this);
  rbTree.unlink(node);
}

void HighsNodeQueue::link_lower(int64_t node) {
  assert(node != -1);
  NodeLowerRbTree rbTree(this);
  rbTree.link(node);
}

void HighsNodeQueue::unlink_lower(int64_t node) {
  assert(node != -1);
  NodeLowerRbTree rbTree(this);
  rbTree.unlink(node);
}

void HighsNodeQueue::link_suboptimal(int64_t node) {
  assert(node != -1);
  SuboptimalNodeRbTree rbTree(this);
  rbTree.link(node);
  ++numSuboptimal;
}

void HighsNodeQueue::unlink_suboptimal(int64_t node) {
  assert(node != -1);
  SuboptimalNodeRbTree rbTree(this);
  rbTree.unlink(node);
  --numSuboptimal;
}

// The order of the ordered (value, node) sets the sides replace: values by
// <, ties (equal values, i.e. only +0.0 against -0.0) by node.
static bool keyLess(double v1, int64_t n1, double v2, int64_t n2) {
  return std::make_pair(v1, n1) < std::make_pair(v2, n2);
}

void HighsNodeQueue::linkKey(std::vector<BoundKey>& keys, double& pruneEnd,
                             ExtremeKey& extreme, bool upperSide, double val,
                             int64_t node, HighsInt link) {
  nodes[node].domchglinks[link] = (HighsInt)keys.size();
  if (keys.empty()) {
    extreme.val = val;
    extreme.node = node;
    extreme.valid = true;
  } else if (extreme.valid &&
             (upperSide ? keyLess(extreme.val, extreme.node, val, node)
                        : keyLess(val, node, extreme.val, extreme.node))) {
    extreme.val = val;
    extreme.node = node;
  }
  if (upperSide ? val < pruneEnd : val > pruneEnd) pruneEnd = val;
  keys.push_back(BoundKey{val, node, link});
}

void HighsNodeQueue::unlinkKey(std::vector<BoundKey>& keys, double& pruneEnd,
                               ExtremeKey& extreme, bool upperSide,
                               HighsInt pos) {
  assert(pos >= 0 && pos < (HighsInt)keys.size());
  if (extreme.valid && keys[pos].node == extreme.node) extreme.valid = false;
  if (pos + 1 != (HighsInt)keys.size()) {
    keys[pos] = keys.back();
    nodes[keys[pos].node].domchglinks[keys[pos].link] = pos;
  }
  keys.pop_back();
  if (keys.empty()) pruneEnd = upperSide ? kHighsInf : -kHighsInf;
}

void HighsNodeQueue::link_domchgs(int64_t node) {
  assert(node != -1);
  HighsInt numchgs = nodes[node].domchgstack.size();
  nodes[node].domchglinks.resize(numchgs);

  for (HighsInt i = 0; i != numchgs; ++i) {
    // Row-based domain changes (complementarity "row-active" branching,
    // see HighsDomainChange::column) store a ROW index in .column, not a
    // column index. The per-column key sides are sized to numCol
    // and exist purely for column-bound-indexed queries (numNodesUp/Down)
    // -- indexing them with a row index is an
    // out-of-bounds heap write once the row index reaches/exceeds numCol,
    // which row-heavy instances do routinely. There is no row-indexed
    // equivalent of this structure, so row-based changes are simply not
    // tracked here (leaving domchglinks[i] unset for them -- unlink_domchgs
    // below must skip the exact same entries).
    if (nodes[node].domchgstack[i].isRow) continue;
    double val = nodes[node].domchgstack[i].boundval;
    HighsInt col = nodes[node].domchgstack[i].column;
#ifndef NDEBUG
    // One key per node and side (pruneInfeasibleNodes relies on it): an
    // earlier change of this node on the same side would be the last key
    // pushed there.
    {
      const std::vector<BoundKey>& sideKeys =
          nodes[node].domchgstack[i].boundtype == HighsBoundType::kLower
              ? colLowerKeys[col]
              : colUpperKeys[col];
      assert(sideKeys.empty() || sideKeys.back().node != node);
    }
#endif
    switch (nodes[node].domchgstack[i].boundtype) {
      case HighsBoundType::kLower:
        linkKey(colLowerKeys[col], colLowerPruneEnd[col], colLowerMinKey[col],
                false, val, node, i);
        break;
      case HighsBoundType::kUpper:
        linkKey(colUpperKeys[col], colUpperPruneEnd[col], colUpperMaxKey[col],
                true, val, node, i);
    }
  }
}

void HighsNodeQueue::unlink_domchgs(int64_t node) {
  assert(node != -1);
  HighsInt numchgs = nodes[node].domchgstack.size();

  for (HighsInt i = 0; i != numchgs; ++i) {
    // see the matching skip in link_domchgs above -- these entries were
    // never inserted, so domchglinks[i] holds no valid link to erase.
    if (nodes[node].domchgstack[i].isRow) continue;
    HighsInt col = nodes[node].domchgstack[i].column;
    switch (nodes[node].domchgstack[i].boundtype) {
      case HighsBoundType::kLower:
        unlinkKey(colLowerKeys[col], colLowerPruneEnd[col], colLowerMinKey[col],
                  false, nodes[node].domchglinks[i]);
        break;
      case HighsBoundType::kUpper:
        unlinkKey(colUpperKeys[col], colUpperPruneEnd[col], colUpperMaxKey[col],
                  true, nodes[node].domchglinks[i]);
    }
  }

  nodes[node].domchglinks.clear();
  nodes[node].domchglinks.shrink_to_fit();
}

double HighsNodeQueue::extremeKeyValue(const std::vector<BoundKey>& keys,
                                       ExtremeKey& extreme, bool upperSide) {
  assert(!keys.empty());
  if (!extreme.valid) {
    const BoundKey* best = &keys[0];
    for (const BoundKey& k : keys)
      if (upperSide ? keyLess(best->val, best->node, k.val, k.node)
                    : keyLess(k.val, k.node, best->val, best->node))
        best = &k;
    extreme.val = best->val;
    extreme.node = best->node;
    extreme.valid = true;
  }
  return extreme.val;
}

// min > bound (upperSide: max < bound) fails exactly when some key is at or
// below (above) bound.  The scan starts where the last one stopped: a key
// that sat at the global bound usually still does.  A scan that finds none
// has read every key and leaves the extreme known (the smallest (value,
// node) pair does not depend on the order of the scan).
bool HighsNodeQueue::sideHoldsBound(const std::vector<BoundKey>& keys,
                                    ExtremeKey& extreme, HighsInt& holdPos,
                                    bool upperSide, double bound) {
  const HighsInt n = keys.size();
  const HighsInt start = holdPos < n ? holdPos : 0;
  const BoundKey* best = &keys[start];
  for (HighsInt k = start; k != n; ++k) {
    const BoundKey& key = keys[k];
    if (upperSide ? key.val >= bound : key.val <= bound) {
      holdPos = k;
      return true;
    }
    if (upperSide ? keyLess(best->val, best->node, key.val, key.node)
                  : keyLess(key.val, key.node, best->val, best->node))
      best = &key;
  }
  for (HighsInt k = 0; k != start; ++k) {
    const BoundKey& key = keys[k];
    if (upperSide ? key.val >= bound : key.val <= bound) {
      holdPos = k;
      return true;
    }
    if (upperSide ? keyLess(best->val, best->node, key.val, key.node)
                  : keyLess(key.val, key.node, best->val, best->node))
      best = &key;
  }
  extreme.val = best->val;
  extreme.node = best->node;
  extreme.valid = true;
  return false;
}

// The largest lower-side (upperSide: smallest upper-side) value: the exact
// prune end.  Not extremeKeyValue's scan, which looks for the opposite
// extreme with node tie-breaks.
double HighsNodeQueue::exactPruneEnd(const std::vector<BoundKey>& keys,
                                     bool upperSide) {
  assert(!keys.empty());
  double e = keys[0].val;
  for (const BoundKey& k : keys)
    if (upperSide ? k.val < e : k.val > e) e = k.val;
  return e;
}

// The ordered sets answered these with (val, kHighsIInf) / (val, -1) probes;
// node ids lie strictly between, so the counts compare values only.
int64_t HighsNodeQueue::countAbove(const std::vector<BoundKey>& keys,
                                   double val) {
  int64_t n = 0;
  for (const BoundKey& k : keys) n += k.val > val;
  return n;
}

int64_t HighsNodeQueue::countBelow(const std::vector<BoundKey>& keys,
                                   double val) {
  int64_t n = 0;
  for (const BoundKey& k : keys) n += k.val < val;
  return n;
}

double HighsNodeQueue::link(int64_t node) {
  numDomchgs += int64_t(nodes[node].domchgstack.size());
  if (nodes[node].lower_bound > optimality_limit) {
    assert(nodes[node].estimate != kHighsInf);
    nodes[node].estimate = kHighsInf;
    link_suboptimal(node);
    link_domchgs(node);
    return std::ldexp(1.0, 1 - nodes[node].depth);
  }

  link_estim(node);
  link_lower(node);
  link_domchgs(node);
  return 0.0;
}

// A node dropped without being taken up: its start tag goes with it, so a
// state the LP backend kept for it (LpStartTag::holder) can be released.
void HighsNodeQueue::unlinkPruned(int64_t node) {
  unlink(node);
  nodes[node].start = LpStartTag();
}

void HighsNodeQueue::unlink(int64_t node) {
  if (nodes[node].estimate == kHighsInf) {
    unlink_suboptimal(node);
  } else {
    unlink_estim(node);
    unlink_lower(node);
  }
  unlink_domchgs(node);
  numDomchgs -= int64_t(nodes[node].domchgstack.size());
  freeslots.push(node);
}

void HighsNodeQueue::setNumCol(HighsInt numCol) {
  if (this->numCol == numCol) return;
  this->numCol = numCol;
  colLowerKeys.clear();
  colUpperKeys.clear();
  colLowerKeys.resize(numCol);
  colUpperKeys.resize(numCol);
  colLowerPruneEnd.assign(numCol, -kHighsInf);
  colUpperPruneEnd.assign(numCol, kHighsInf);
  colLowerMinKey.assign(numCol, ExtremeKey());
  colUpperMaxKey.assign(numCol, ExtremeKey());
  colLowerHoldPos.assign(numCol, 0);
  colUpperHoldPos.assign(numCol, 0);
}

void HighsNodeQueue::checkGlobalBounds(HighsInt col, double lb, double ub,
                                       double feastol,
                                       HighsCDouble& treeweight) {
  // Exit (called for every column at every driver round) unless an open node
  // has a lower bound at or above ub + feastol or an upper bound at or below
  // lb - feastol.  The kept bounds on the extreme values decide most calls;
  // a bound left loose by erases is tightened by a scan before it decides.
  const std::vector<BoundKey>& lowerKeys = colLowerKeys[col];
  const std::vector<BoundKey>& upperKeys = colUpperKeys[col];
  bool pruneLower = colLowerPruneEnd[col] >= ub + feastol;
  if (pruneLower) {
    if (!lowerKeys.empty())
      colLowerPruneEnd[col] = exactPruneEnd(lowerKeys, false);
    pruneLower = colLowerPruneEnd[col] >= ub + feastol;
  }
  bool pruneUpper = colUpperPruneEnd[col] <= lb - feastol;
  if (pruneUpper) {
    if (!upperKeys.empty())
      colUpperPruneEnd[col] = exactPruneEnd(upperKeys, true);
    pruneUpper = colUpperPruneEnd[col] <= lb - feastol;
  }
  if (!pruneLower && !pruneUpper) return;

  std::set<int64_t> delnodes;

  if (pruneLower)
    for (const BoundKey& k : lowerKeys)
      if (k.val >= ub + feastol) delnodes.insert(k.node);

  if (pruneUpper)
    for (const BoundKey& k : upperKeys)
      if (k.val <= lb - feastol) delnodes.insert(k.node);

  for (int64_t delnode : delnodes) {
    if (nodes[delnode].estimate != kHighsInf)
      treeweight += std::ldexp(1.0, 1 - nodes[delnode].depth);
    unlinkPruned(delnode);
  }
}

double HighsNodeQueue::pruneInfeasibleNodes(HighsDomain& globaldomain,
                                            double feastol) {
  size_t numchgs;

  HighsCDouble treeweight = 0.0;

  do {
    if (globaldomain.infeasible()) break;

    numchgs = globaldomain.getDomainChangeStack().size();

    assert(numCol == (HighsInt)globaldomain.col_lower_.size());

    for (HighsInt i = 0; i < numCol; ++i) {
      checkGlobalBounds(i, globaldomain.col_lower_[i],
                        globaldomain.col_upper_[i], feastol, treeweight);
    }

    size_t numopennodes = numNodes();
    if (numopennodes == 0) break;

    // A side that holds a key of every open node bounds the global domain
    // by its extreme key.  With one key per node and side (queued stacks
    // are reduced) such a side is one of any open node's sides; the sides
    // go in the order of a sweep over the columns, lower side first.  A
    // side whose extreme is unknown is scanned for a key at the global
    // bound before its extreme is.
    deduceSides.clear();
    const int64_t anyNode = lowerMin != -1 ? lowerMin : suboptimalMin;
    assert(anyNode != -1);
    for (const HighsDomainChange& chg : nodes[anyNode].domchgstack) {
      if (chg.isRow) continue;
      if (chg.boundtype == HighsBoundType::kLower) {
        if (colLowerKeys[chg.column].size() == numopennodes)
          deduceSides.push_back(2 * chg.column);
      } else if (colUpperKeys[chg.column].size() == numopennodes)
        deduceSides.push_back(2 * chg.column + 1);
    }
    std::sort(deduceSides.begin(), deduceSides.end());

    for (HighsInt side : deduceSides) {
      const HighsInt i = side >> 1;
      if (!(side & 1)) {
        if (!colLowerMinKey[i].valid &&
            sideHoldsBound(colLowerKeys[i], colLowerMinKey[i],
                           colLowerHoldPos[i], false,
                           globaldomain.col_lower_[i]))
          continue;
        double globallb =
            extremeKeyValue(colLowerKeys[i], colLowerMinKey[i], false);
        if (globallb > globaldomain.col_lower_[i]) {
          globaldomain.changeBound(HighsBoundType::kLower, i, globallb,
                                   HighsDomain::Reason::unspecified());
          if (globaldomain.infeasible()) break;
        }
      } else {
        if (!colUpperMaxKey[i].valid &&
            sideHoldsBound(colUpperKeys[i], colUpperMaxKey[i],
                           colUpperHoldPos[i], true,
                           globaldomain.col_upper_[i]))
          continue;
        double globalub =
            extremeKeyValue(colUpperKeys[i], colUpperMaxKey[i], true);
        if (globalub < globaldomain.col_upper_[i]) {
          globaldomain.changeBound(HighsBoundType::kUpper, i, globalub,
                                   HighsDomain::Reason::unspecified());
          if (globaldomain.infeasible()) break;
        }
      }
    }

    globaldomain.propagate();
  } while (numchgs != globaldomain.getDomainChangeStack().size());

  return double(treeweight);
}

double HighsNodeQueue::pruneNode(int64_t nodeId) {
  double treeweight = nodes[nodeId].estimate != kHighsInf
                          ? std::ldexp(1.0, 1 - nodes[nodeId].depth)
                          : 0.0;
  unlinkPruned(nodeId);
  return treeweight;
}

double HighsNodeQueue::performBounding(double upper_limit) {
  NodeLowerRbTree lowerTree(this);

  if (lowerTree.empty()) return 0.0;

  HighsCDouble treeweight = 0.0;

  int64_t maxLbNode = lowerTree.last();
  while (maxLbNode != -1) {
    if (nodes[maxLbNode].lower_bound < upper_limit) break;
    int64_t next = lowerTree.predecessor(maxLbNode);
    treeweight += pruneNode(maxLbNode);
    maxLbNode = next;
  }

  if (optimality_limit < upper_limit) {
    while (maxLbNode != -1) {
      if (nodes[maxLbNode].lower_bound < optimality_limit) break;
      int64_t next = lowerTree.predecessor(maxLbNode);
      assert(nodes[maxLbNode].estimate != kHighsInf);
      unlink_estim(maxLbNode);
      unlink_lower(maxLbNode);
      treeweight += std::ldexp(1.0, 1 - nodes[maxLbNode].depth);
      nodes[maxLbNode].estimate = kHighsInf;
      link_suboptimal(maxLbNode);
      maxLbNode = next;
    }
  }

  if (numSuboptimal) {
    SuboptimalNodeRbTree suboptimalTree(this);
    maxLbNode = suboptimalTree.last();
    while (maxLbNode != -1) {
      if (nodes[maxLbNode].lower_bound < upper_limit) break;
      int64_t next = suboptimalTree.predecessor(maxLbNode);
      unlinkPruned(maxLbNode);
      maxLbNode = next;
    }
  }

  return double(treeweight);
}

double HighsNodeQueue::emplaceNode(std::vector<HighsDomainChange>&& domchgs,
                                   std::vector<HighsInt>&& branchPositions,
                                   double lower_bound, double estimate,
                                   HighsInt depth, LpStartTag start) {
  int64_t pos;

  assert(estimate != kHighsInf);

  if (freeslots.empty()) {
    pos = nodes.size();
    nodes.emplace_back(std::move(domchgs), std::move(branchPositions),
                       lower_bound, estimate, depth);
  } else {
    pos = freeslots.top();
    freeslots.pop();
    nodes[pos] = OpenNode(std::move(domchgs), std::move(branchPositions),
                          lower_bound, estimate, depth);
  }

  nodes[pos].start = std::move(start);
  assert(nodes[pos].lower_bound == lower_bound);
  assert(nodes[pos].estimate == estimate);
  assert(nodes[pos].depth == depth);

  return link(pos);
}

HighsNodeQueue::OpenNode&& HighsNodeQueue::popBestNode() {
  int64_t bestNode = hybridEstimMin;

  unlink(bestNode);

  return std::move(nodes[bestNode]);
}

HighsNodeQueue::OpenNode&& HighsNodeQueue::popBestBoundNode() {
  int64_t bestBoundNode = lowerMin;

  unlink(bestBoundNode);

  return std::move(nodes[bestBoundNode]);
}

double HighsNodeQueue::getBestLowerBound() const {
  double lb = lowerMin == -1 ? kHighsInf : nodes[lowerMin].lower_bound;

  if (suboptimalMin == -1) return lb;

  return std::min(nodes[suboptimalMin].lower_bound, lb);
}

HighsInt HighsNodeQueue::getBestBoundDomchgStackSize() const {
  HighsInt domchgStackSize = lowerMin == -1
                                 ? kHighsIInf
                                 : HighsInt(nodes[lowerMin].domchgstack.size());
  if (suboptimalMin == -1) return domchgStackSize;

  return std::min(HighsInt(nodes[suboptimalMin].domchgstack.size()),
                  domchgStackSize);
}

void HighsNodeQueue::clear() {
  const bool original = false;
  HighsNodeQueue nodequeue;
  nodequeue.setNumCol(numCol);
  if (original) {
    *this = std::move(nodequeue);
  } else {
    (*this).nodes = std::move(nodequeue.nodes);
    (*this).colLowerKeys = std::move(nodequeue.colLowerKeys);
    (*this).colUpperKeys = std::move(nodequeue.colUpperKeys);
    (*this).colLowerPruneEnd = std::move(nodequeue.colLowerPruneEnd);
    (*this).colUpperPruneEnd = std::move(nodequeue.colUpperPruneEnd);
    (*this).colLowerMinKey = std::move(nodequeue.colLowerMinKey);
    (*this).colUpperMaxKey = std::move(nodequeue.colUpperMaxKey);
    (*this).colLowerHoldPos = std::move(nodequeue.colLowerHoldPos);
    (*this).colUpperHoldPos = std::move(nodequeue.colUpperHoldPos);
    (*this).freeslots = std::move(nodequeue.freeslots);
    (*this).lowerRoot = nodequeue.lowerRoot;
    (*this).lowerMin = nodequeue.lowerMin;
    (*this).hybridEstimRoot = nodequeue.hybridEstimRoot;
    (*this).hybridEstimMin = nodequeue.hybridEstimMin;
    (*this).suboptimalRoot = nodequeue.suboptimalRoot;
    (*this).suboptimalMin = nodequeue.suboptimalMin;
    (*this).numSuboptimal = nodequeue.numSuboptimal;
    (*this).optimality_limit = nodequeue.optimality_limit;
    (*this).numCol = nodequeue.numCol;
    (*this).numDomchgs = 0;
  }
}
