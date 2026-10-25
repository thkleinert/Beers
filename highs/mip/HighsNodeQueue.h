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
#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <queue>
#include <set>
#include <vector>

#include "lp_data/HConst.h"
#include "mip/HighsDomainChange.h"
#include "util/HighsCDouble.h"
#include "util/HighsRbTree.h"

class HighsDomain;
class HighsLpRelaxation;

class HighsNodeQueue {
 public:
  template <int S>
  struct ChunkWithSize {
    ChunkWithSize* next;
    typename std::aligned_storage<S, alignof(std::max_align_t)>::type storage;
  };

  using Chunk =
      ChunkWithSize<4096 - offsetof(ChunkWithSize<sizeof(void*)>, storage)>;

  struct AllocatorState {
    void* freeListHead = nullptr;
    char* currChunkStart = nullptr;
    char* currChunkEnd = nullptr;
    Chunk* chunkListHead = nullptr;

    AllocatorState() = default;
    AllocatorState(const AllocatorState&) = delete;
    AllocatorState(AllocatorState&& other)
        : freeListHead(other.freeListHead),
          currChunkStart(other.currChunkStart),
          currChunkEnd(other.currChunkEnd),
          chunkListHead(other.chunkListHead) {
      other.chunkListHead = nullptr;
    }

    AllocatorState& operator=(const AllocatorState&) = delete;

    AllocatorState& operator=(AllocatorState&& other) {
      freeListHead = other.freeListHead;
      currChunkStart = other.currChunkStart;
      currChunkEnd = other.currChunkEnd;
      chunkListHead = other.chunkListHead;

      other.chunkListHead = nullptr;
      return *this;
    }

    ~AllocatorState() {
      while (chunkListHead) {
        Chunk* delChunk = chunkListHead;
        chunkListHead = delChunk->next;
        delete delChunk;
      }
    }
  };

  template <typename T>
  class NodesetAllocator {
    union FreelistNode {
      FreelistNode* next;
      typename std::aligned_storage<sizeof(T), alignof(T)>::type storage;
    };

   public:
    AllocatorState* state;
    using value_type = T;
    using size_type = std::size_t;
    using propagate_on_container_move_assignment = std::true_type;

    NodesetAllocator(AllocatorState* state) : state(state) {}
    NodesetAllocator(const NodesetAllocator& other) noexcept = default;
    template <typename U>
    NodesetAllocator(const NodesetAllocator<U>& other) noexcept
        : state(other.state) {}
    NodesetAllocator(NodesetAllocator&& other) noexcept = default;
    NodesetAllocator& operator=(const NodesetAllocator&) noexcept = default;
    NodesetAllocator& operator=(NodesetAllocator&& other) noexcept = default;
    ~NodesetAllocator() noexcept = default;

    T* allocate(size_type n) {
      if (n == 1) {
        T* ptr = reinterpret_cast<T*>(state->freeListHead);
        if (ptr) {
          state->freeListHead =
              reinterpret_cast<FreelistNode*>(state->freeListHead)->next;
        } else {
          ptr = reinterpret_cast<T*>(state->currChunkStart);
          if (!ptr || state->currChunkStart + sizeof(FreelistNode) >
                          state->currChunkEnd) {
            auto newChunk = new Chunk;
            newChunk->next = state->chunkListHead;
            state->chunkListHead = newChunk;
            state->currChunkStart = reinterpret_cast<char*>(&newChunk->storage);
            state->currChunkEnd =
                state->currChunkStart + sizeof(newChunk->storage);
            ptr = reinterpret_cast<T*>(state->currChunkStart);
            state->currChunkStart += sizeof(FreelistNode);
          } else {
            state->currChunkStart += sizeof(FreelistNode);
          }
        }
        return ptr;
      }

      return static_cast<T*>(::operator new(n * sizeof(T)));
    }

    void deallocate(T* ptr, size_type n) noexcept {
      if (n == 1) {
        FreelistNode* node = reinterpret_cast<FreelistNode*>(ptr);
        node->next = reinterpret_cast<FreelistNode*>(state->freeListHead);
        state->freeListHead = node;
      } else {
        ::operator delete(ptr);
      }
    }
  };

  using NodeSet = std::set<std::pair<double, int64_t>,
                           std::less<std::pair<double, int64_t>>,
                           NodesetAllocator<std::pair<double, int64_t>>>;

  // Open nodes by the bound one of their stacked domain changes puts on a
  // column side (colLowerNodes / colUpperNodes), keyed by (bound value, node).
  // Keys live in per-value buckets of unordered node lists while the side
  // holds at most kMaxValueBuckets distinct values; keys of further values
  // (and -0.0, kept apart from +0.0) live in the ordered NodeSet.  A bucket
  // insert or erase is a short search over the side's distinct values plus a
  // vector push or swap-remove, where the set pays a red-black-tree search
  // whose nodes are scattered over the heap (binary columns of long queues).
  // No query depends on the order within a bucket: the global-bound prune
  // collects node ids into an ordered set, the counts are sums, the extreme
  // keys break value ties by node as the set does, and sortedUpNodes /
  // sortedDownNodes sort.
  struct BucketEntry {
    int64_t node;
    HighsInt link;  // index of the domain change in the node's stack
  };
  struct ValueBucket {
    double val;
    std::vector<BucketEntry> entries;
  };
  struct ColumnBuckets {
    std::vector<ValueBucket> buckets;  // ascending val, none empty
    int64_t count = 0;
  };
  static constexpr HighsInt kMaxValueBuckets = 16;
  struct DomchgLink {
    NodeSet::iterator it;  // when pos < 0
    HighsInt pos = -1;     // >= 0: the entry's position in its value bucket
  };

  struct OpenNode {
    std::vector<HighsDomainChange> domchgstack;
    std::vector<HighsInt> branchings;
    std::vector<DomchgLink> domchglinks;
    double lower_bound;
    double estimate;
    HighsInt depth;
    highs::RbTreeLinks<int64_t> lowerLinks;
    highs::RbTreeLinks<int64_t> hybridEstimLinks;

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

  std::unique_ptr<AllocatorState> allocatorState;
  std::vector<OpenNode> nodes;
  // Total length of the domchgstacks of the linked nodes (see estimatedBytes).
  int64_t numDomchgs = 0;
  std::priority_queue<int64_t, std::vector<int64_t>, std::greater<int64_t>>
      freeslots;

  struct GlobalOperatorDelete {
    template <typename T>
    void operator()(T* x) const {
      ::operator delete(x);
    }
  };
  using NodeSetArray = std::unique_ptr<NodeSet, GlobalOperatorDelete>;
  NodeSetArray colLowerNodesPtr;
  NodeSetArray colUpperNodesPtr;
  std::vector<std::unique_ptr<ColumnBuckets>> colLowerBuckets;
  std::vector<std::unique_ptr<ColumnBuckets>> colUpperBuckets;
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

  static bool bucketValue(double val) {
    return !(val == 0.0 && std::signbit(val)) && val == val;
  }

  // insert (val, node) for the node's domain change `link` into one side
  void linkKey(NodeSet& set, std::unique_ptr<ColumnBuckets>& cb, double val,
               int64_t node, HighsInt link);
  void unlinkKey(NodeSet& set, std::unique_ptr<ColumnBuckets>& cb, double val,
                 const DomchgLink& dl);

  static int64_t sideSize(const NodeSet& set,
                          const std::unique_ptr<ColumnBuckets>& cb) {
    return int64_t(set.size()) + (cb ? cb->count : 0);
  }
  // the value of the smallest / largest (val, node) key of a non-empty side
  static double minKeyValue(const NodeSet& set,
                            const std::unique_ptr<ColumnBuckets>& cb);
  static double maxKeyValue(const NodeSet& set,
                            const std::unique_ptr<ColumnBuckets>& cb);
  // number of keys whose value is above (below) val
  static int64_t countAbove(const NodeSet& set,
                            const std::unique_ptr<ColumnBuckets>& cb,
                            double val);
  static int64_t countBelow(const NodeSet& set,
                            const std::unique_ptr<ColumnBuckets>& cb,
                            double val);
  static std::vector<std::pair<double, int64_t>> sortedKeys(
      const NodeSet& set, const std::unique_ptr<ColumnBuckets>& cb);

  double link(int64_t node);

  void unlink(int64_t node);

 public:
  void setOptimalityLimit(double optimality_limit) {
    this->optimality_limit = optimality_limit;
  }

  double performBounding(double upper_limit);

  void setNumCol(HighsInt numcol);

  double emplaceNode(std::vector<HighsDomainChange>&& domchgs,
                     std::vector<HighsInt>&& branchings, double lower_bound,
                     double estimate, HighsInt depth);

  OpenNode&& popBestNode();

  OpenNode&& popBestBoundNode();

  int64_t numNodesUp(HighsInt col) const {
    return sideSize(colLowerNodesPtr.get()[col], colLowerBuckets[col]);
  }

  int64_t numNodesDown(HighsInt col) const {
    return sideSize(colUpperNodesPtr.get()[col], colUpperBuckets[col]);
  }

  // open nodes whose lower bound on col is above val
  int64_t numNodesUp(HighsInt col, double val) const {
    assert(numCol > col);
    return countAbove(colLowerNodesPtr.get()[col], colLowerBuckets[col], val);
  }

  // open nodes whose upper bound on col is below val
  int64_t numNodesDown(HighsInt col, double val) const {
    assert(numCol > col);
    return countBelow(colUpperNodesPtr.get()[col], colUpperBuckets[col], val);
  }

  // the (bound value, node) keys of the open nodes with a lower (upper) bound
  // on col, in ascending order
  std::vector<std::pair<double, int64_t>> sortedUpNodes(HighsInt col) const {
    return sortedKeys(colLowerNodesPtr.get()[col], colLowerBuckets[col]);
  }

  std::vector<std::pair<double, int64_t>> sortedDownNodes(HighsInt col) const {
    return sortedKeys(colUpperNodesPtr.get()[col], colUpperBuckets[col]);
  }

  double pruneInfeasibleNodes(HighsDomain& globaldomain, double feastol);

  double pruneNode(int64_t nodeId);

  double getBestLowerBound() const;

  HighsInt getBestBoundDomchgStackSize() const;

  void clear();

  int64_t numNodes() const { return nodes.size() - freeslots.size(); }

  // Estimated heap bytes held by the open nodes: per stored domain change a
  // HighsDomainChange (16), its NodeSet iterator (8) and the red-black-tree
  // entry that link_domchgs() allocates (48), plus one
  // OpenNode slot and its vector headers per node.  Measured with massif on a
  // 112k-node tree (tree-25_3-3-3_002); the estimate depends only on queue
  // contents, so a limit on it is deterministic.
  double estimatedBytes() const {
    constexpr double kBytesPerDomchg = 72.0;
    constexpr double kBytesPerNode = double(sizeof(OpenNode)) + 48.0;
    return kBytesPerDomchg * double(numDomchgs) +
           kBytesPerNode * double(numNodes());
  }

  int64_t numActiveNodes() const {
    return nodes.size() - freeslots.size() - numSuboptimal;
  }

  bool empty() const { return numActiveNodes() == 0; }
};

template <typename T, typename U>
bool operator==(const HighsNodeQueue::NodesetAllocator<T>&,
                const HighsNodeQueue::NodesetAllocator<U>&) {
  return true;
}

template <typename T, typename U>
bool operator!=(const HighsNodeQueue::NodesetAllocator<T>&,
                const HighsNodeQueue::NodesetAllocator<U>&) {
  return false;
}

#endif
