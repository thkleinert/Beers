/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/BeersNodeQueue.cpp; modified for Beers.
#include "mip/BeersNodeQueue.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>
#include <tuple>
#include <unordered_map>

#include "beers/data/env_flag.hpp"
#include "lp_data/HConst.h"
#include "mip/BeersDomain.h"
#include "mip/BeersLpRelaxation.h"
#include "mip/BeersMipSolverData.h"
#include "util/BeersSplay.h"

#define ESTIMATE_WEIGHT .5
#define LOWERBOUND_WEIGHT .5

namespace beers {
template <>
struct RbTreeTraits<BeersNodeQueue::NodeLowerRbTree> {
  using KeyType = std::tuple<double, BeersInt, double, int64_t>;
  using LinkType = int64_t;
};

template <>
struct RbTreeTraits<BeersNodeQueue::NodeHybridEstimRbTree> {
  using KeyType = std::tuple<double, BeersInt, int64_t>;
  using LinkType = int64_t;
};

template <>
struct RbTreeTraits<BeersNodeQueue::SuboptimalNodeRbTree> {
  using KeyType = std::pair<double, int64_t>;
  using LinkType = int64_t;
};
}  // namespace highs

using namespace beers;

class BeersNodeQueue::NodeLowerRbTree : public CacheMinRbTree<NodeLowerRbTree> {
  BeersNodeQueue* nodeQueue;

 public:
  NodeLowerRbTree(BeersNodeQueue* nodeQueue)
      : CacheMinRbTree<NodeLowerRbTree>(nodeQueue->lowerRoot,
                                        nodeQueue->lowerMin),
        nodeQueue(nodeQueue) {}

  RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) {
    return nodeQueue->nodes[node].lowerLinks;
  }
  const RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) const {
    return nodeQueue->nodes[node].lowerLinks;
  }
  std::tuple<double, BeersInt, double, int64_t> getKey(int64_t node) const {
    return std::make_tuple(
        nodeQueue->nodes[node].lower_bound, nodeQueue->nodes[node].stackSize,
        nodeQueue->nodes[node].estimate, node);
  }
};

class BeersNodeQueue::NodeHybridEstimRbTree
    : public CacheMinRbTree<NodeHybridEstimRbTree> {
  BeersNodeQueue* nodeQueue;

 public:
  NodeHybridEstimRbTree(BeersNodeQueue* nodeQueue)
      : CacheMinRbTree<NodeHybridEstimRbTree>(nodeQueue->hybridEstimRoot,
                                              nodeQueue->hybridEstimMin),
        nodeQueue(nodeQueue) {}

  RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) {
    return nodeQueue->nodes[node].hybridEstimLinks;
  }
  const RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) const {
    return nodeQueue->nodes[node].hybridEstimLinks;
  }
  std::tuple<double, BeersInt, int64_t> getKey(int64_t node) const {
    constexpr double kLbWeight = 0.5;
    constexpr double kEstimWeight = 0.5;
    return std::make_tuple(kLbWeight * nodeQueue->nodes[node].lower_bound +
                               kEstimWeight * nodeQueue->nodes[node].estimate,
                           -nodeQueue->nodes[node].stackSize,
                           node);
  }
};

class BeersNodeQueue::SuboptimalNodeRbTree
    : public CacheMinRbTree<SuboptimalNodeRbTree> {
  BeersNodeQueue* nodeQueue;

 public:
  SuboptimalNodeRbTree(BeersNodeQueue* nodeQueue)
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

void BeersNodeQueue::link_estim(int64_t node) {
  assert(node != -1);
  NodeHybridEstimRbTree rbTree(this);
  rbTree.link(node);
}

void BeersNodeQueue::unlink_estim(int64_t node) {
  assert(node != -1);
  NodeHybridEstimRbTree rbTree(this);
  rbTree.unlink(node);
}

void BeersNodeQueue::link_lower(int64_t node) {
  assert(node != -1);
  NodeLowerRbTree rbTree(this);
  rbTree.link(node);
}

void BeersNodeQueue::unlink_lower(int64_t node) {
  assert(node != -1);
  NodeLowerRbTree rbTree(this);
  rbTree.unlink(node);
}

void BeersNodeQueue::link_suboptimal(int64_t node) {
  assert(node != -1);
  SuboptimalNodeRbTree rbTree(this);
  rbTree.link(node);
  ++numSuboptimal;
}

void BeersNodeQueue::unlink_suboptimal(int64_t node) {
  assert(node != -1);
  SuboptimalNodeRbTree rbTree(this);
  rbTree.unlink(node);
  --numSuboptimal;
}

double BeersNodeQueue::link(int64_t node) {
  // the node's chain was attached (and its entries counted) by the emplace
  double treeweight = 0.0;
  if (nodes[node].lower_bound > optimality_limit) {
    assert(nodes[node].estimate != kBeersInf);
    nodes[node].estimate = kBeersInf;
    link_suboptimal(node);
    treeweight = std::ldexp(1.0, 1 - nodes[node].depth);
  } else {
    link_estim(node);
    link_lower(node);
  }
  const double bytes = footprint().bytes;
  if (bytes > peakBytes) peakBytes = bytes;
  return treeweight;
}

void BeersNodeQueue::unlink(int64_t node) {
  if (nodes[node].estimate == kBeersInf) {
    unlink_suboptimal(node);
  } else {
    unlink_estim(node);
    unlink_lower(node);
  }
  detachNode(node);
  if (selfCheck_) checkRef_.erase(node);
  freeslots.push(node);
  publishTally();
}

void BeersNodeQueue::setNumCol(BeersInt numCol) {
  if (this->numCol == numCol) return;
  this->numCol = numCol;
  colLowerPruneEnd.assign(numCol, -kBeersInf);
  colUpperPruneEnd.assign(numCol, kBeersInf);
  colLowerRecs_.clear();
  colUpperRecs_.clear();
  colLowerRecs_.resize(numCol);
  colUpperRecs_.resize(numCol);
  colSideLast_.assign(2 * size_t(numCol), -1);
  colLowerCount_.assign(numCol, 0);
  colUpperCount_.assign(numCol, 0);
  sideHist_.assign(2 * size_t(numCol), -1);
  hists_.clear();
  freeHists_.clear();
  sideStamp_.assign(2 * size_t(numCol), 0);
  curStamp_ = 0;
}

// Exit (called for every column at every driver round) unless an open node
// has a lower bound at or above ub + feastol or an upper bound at or below
// lb - feastol.  The kept bounds on the extreme values decide most calls; a
// bound left loose by erases is tightened by a scan before it decides.  The
// nodes to prune are those below the records that are the first of their
// side at or beyond the threshold.
void BeersNodeQueue::checkGlobalBounds(BeersInt col, double lb, double ub,
                                       double feastol,
                                       BeersCDouble& treeweight) {
  const std::vector<SideRec>& lowerRecs = colLowerRecs_[col];
  const std::vector<SideRec>& upperRecs = colUpperRecs_[col];
  bool pruneLower = colLowerPruneEnd[col] >= ub + feastol;
  if (pruneLower) {
    if (!lowerRecs.empty()) {
      double e = lowerRecs[0].val;
      for (const SideRec& r : lowerRecs) e = std::max(e, r.val);
      colLowerPruneEnd[col] = e;
    }
    pruneLower = colLowerPruneEnd[col] >= ub + feastol;
  }
  bool pruneUpper = colUpperPruneEnd[col] <= lb - feastol;
  if (pruneUpper) {
    if (!upperRecs.empty()) {
      double e = upperRecs[0].val;
      for (const SideRec& r : upperRecs) e = std::min(e, r.val);
      colUpperPruneEnd[col] = e;
    }
    pruneUpper = colUpperPruneEnd[col] <= lb - feastol;
  }
  if (!pruneLower && !pruneUpper) return;

  std::set<int64_t> delnodes;
  if (pruneLower)
    for (const SideRec& r : lowerRecs)
      if (r.val >= ub + feastol && !(r.predVal >= ub + feastol))
        collectSubtreeNodes(r.seg, delnodes);
  if (pruneUpper)
    for (const SideRec& r : upperRecs)
      if (r.val <= lb - feastol && !(r.predVal <= lb - feastol))
        collectSubtreeNodes(r.seg, delnodes);

  for (int64_t delnode : delnodes) {
    if (nodes[delnode].estimate != kBeersInf)
      treeweight += std::ldexp(1.0, 1 - nodes[delnode].depth);
    unlinkPruned(delnode);
  }
}

double BeersNodeQueue::pruneInfeasibleNodes(BeersDomain& globaldomain,
                                            double feastol) {
  size_t numchgs;

  BeersCDouble treeweight = 0.0;

  do {
    if (globaldomain.infeasible()) break;

    numchgs = globaldomain.getDomainChangeStack().size();

    assert(numCol == (BeersInt)globaldomain.col_lower_.size());

    for (BeersInt i = 0; i < numCol; ++i) {
      checkGlobalBounds(i, globaldomain.col_lower_[i],
                        globaldomain.col_upper_[i], feastol, treeweight);
    }

    size_t numopennodes = numNodes();
    if (numopennodes == 0) break;

    const int64_t anyNode = lowerMin != -1 ? lowerMin : suboptimalMin;
    assert(anyNode != -1);
    deduceGlobalBounds(globaldomain, anyNode, numopennodes);
    globaldomain.propagate();
  } while (numchgs != globaldomain.getDomainChangeStack().size());

  return double(treeweight);
}

double BeersNodeQueue::pruneNode(int64_t nodeId) {
  double treeweight = nodes[nodeId].estimate != kBeersInf
                          ? std::ldexp(1.0, 1 - nodes[nodeId].depth)
                          : 0.0;
  unlinkPruned(nodeId);
  return treeweight;
}

double BeersNodeQueue::performBounding(double upper_limit) {
  NodeLowerRbTree lowerTree(this);

  if (lowerTree.empty()) return 0.0;

  BeersCDouble treeweight = 0.0;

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
      assert(nodes[maxLbNode].estimate != kBeersInf);
      unlink_estim(maxLbNode);
      unlink_lower(maxLbNode);
      treeweight += std::ldexp(1.0, 1 - nodes[maxLbNode].depth);
      nodes[maxLbNode].estimate = kBeersInf;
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

int64_t BeersNodeQueue::placeNode(double lower_bound, double estimate,
                                  BeersInt depth, LpStartTag&& start,
                                  BeersInt stackSize) {
  int64_t pos;

  assert(estimate != kBeersInf);

  if (freeslots.empty()) {
    pos = nodes.size();
    nodes.emplace_back(lower_bound, estimate, depth, stackSize);
  } else {
    pos = freeslots.top();
    freeslots.pop();
    nodes[pos] = OpenNode(lower_bound, estimate, depth, stackSize);
  }

  nodes[pos].start = std::move(start);
  assert(nodes[pos].lower_bound == lower_bound);
  assert(nodes[pos].estimate == estimate);
  assert(nodes[pos].depth == depth);
  if (nodePath_.size() < nodes.size()) nodePath_.resize(nodes.size());
  return pos;
}

double BeersNodeQueue::emplaceNode(std::vector<BeersDomainChange>&& domchgs,
                                   std::vector<BeersInt>&& branchPositions,
                                   double lower_bound, double estimate,
                                   BeersInt depth, LpStartTag start) {
  // A stack handed over whole (the root, a node moved between queues): one
  // segment without a parent.  Queued stacks are reduced, so no entry has
  // an earlier one on its side.
  const BeersInt n = domchgs.size();
  const int64_t pos =
      placeNode(lower_bound, estimate, depth, std::move(start), n);
  int32_t seg = -1;
  if (n != 0) {
    seg = allocSegment(-1);
    size_t b = 0;
    for (BeersInt k = 0; k != n; ++k) {
      const bool chain = b < branchPositions.size() && branchPositions[b] == k;
      if (chain) ++b;
      const bool upper = domchgs[k].boundtype == BeersBoundType::kUpper;
      pushSegEntry(seg, domchgs[k], chain, false,
                   upper ? kBeersInf : -kBeersInf, k);
    }
    assert(segs_[seg].redSize == n);
  }
  attachNode(pos, seg);

  const double treeweight = link(pos);
  publishTally();
  return treeweight;
}

BeersNodeQueue::OpenNode&& BeersNodeQueue::popBestNode() {
  int64_t bestNode = hybridEstimMin;

  materialize(nodePath_[bestNode].seg, nodes[bestNode].domchgstack,
              nodes[bestNode].branchings);
  if (selfCheck_) checkPopped(bestNode);
  unlink(bestNode);

  return std::move(nodes[bestNode]);
}

BeersNodeQueue::OpenNode&& BeersNodeQueue::popBestBoundNode() {
  int64_t bestBoundNode = lowerMin;

  materialize(nodePath_[bestBoundNode].seg, nodes[bestBoundNode].domchgstack,
              nodes[bestBoundNode].branchings);
  if (selfCheck_) checkPopped(bestBoundNode);
  unlink(bestBoundNode);

  return std::move(nodes[bestBoundNode]);
}

double BeersNodeQueue::getBestLowerBound() const {
  double lb = lowerMin == -1 ? kBeersInf : nodes[lowerMin].lower_bound;

  if (suboptimalMin == -1) return lb;

  return std::min(nodes[suboptimalMin].lower_bound, lb);
}

BeersInt BeersNodeQueue::getBestBoundDomchgStackSize() const {
  BeersInt domchgStackSize =
      lowerMin == -1 ? kBeersIInf : nodes[lowerMin].stackSize;
  if (suboptimalMin == -1) return domchgStackSize;

  return std::min(nodes[suboptimalMin].stackSize, domchgStackSize);
}

void BeersNodeQueue::clear() {
  BeersNodeQueue nodequeue;
  nodequeue.setNumCol(numCol);
  (*this).nodes = std::move(nodequeue.nodes);
  (*this).colLowerPruneEnd = std::move(nodequeue.colLowerPruneEnd);
  (*this).colUpperPruneEnd = std::move(nodequeue.colUpperPruneEnd);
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
  // the path tree (the uid counter keeps running, so a search's path
  // cache never matches a segment of the cleared queue)
  (*this).segs_ = std::move(nodequeue.segs_);
  (*this).segBelow_ = std::move(nodequeue.segBelow_);
  (*this).freeSegs_ = std::move(nodequeue.freeSegs_);
  (*this).numSegs_ = 0;
  (*this).numRecs_ = 0;
  (*this).numChainEntries_ = 0;
  (*this).colLowerRecs_ = std::move(nodequeue.colLowerRecs_);
  (*this).colUpperRecs_ = std::move(nodequeue.colUpperRecs_);
  (*this).colLowerCount_ = std::move(nodequeue.colLowerCount_);
  (*this).colUpperCount_ = std::move(nodequeue.colUpperCount_);
  (*this).sideHist_ = std::move(nodequeue.sideHist_);
  (*this).hists_ = std::move(nodequeue.hists_);
  (*this).freeHists_ = std::move(nodequeue.freeHists_);
  (*this).sideStamp_ = std::move(nodequeue.sideStamp_);
  (*this).curStamp_ = 0;
  (*this).nodePath_ = std::move(nodequeue.nodePath_);
  (*this).colSideLast_ = std::move(nodequeue.colSideLast_);
  (*this).rowSideLast_.clear();
  (*this).checkRef_.clear();
  publishTally();
}
