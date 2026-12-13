#include <numeric>

#include "HCheckConfig.h"
#include "catch.hpp"
#include "util/BeersRandom.h"
#include "util/BeersRbTree.h"

using namespace beers;

struct Node {
  BeersInt key;
  RbTreeLinks<BeersInt> links;
};

class MyRbTree;

namespace beers {
template <>
struct RbTreeTraits<MyRbTree> {
  using KeyType = BeersInt;
  using LinkType = BeersInt;
};
}  // namespace highs

class MyRbTree : public RbTree<MyRbTree> {
 public:
  BeersInt root = -1;
  std::vector<Node> nodes;

  MyRbTree() : RbTree<MyRbTree>(root) {}

  RbTreeLinks<BeersInt>& getRbTreeLinks(BeersInt node) {
    return nodes[node].links;
  }
  const RbTreeLinks<BeersInt>& getRbTreeLinks(BeersInt node) const {
    return nodes[node].links;
  }
  BeersInt getKey(BeersInt node) const { return nodes[node].key; }

  bool insert(BeersInt x) {
    std::pair<BeersInt, bool> p = find(x);

    if (p.second) return false;

    BeersInt newNode = nodes.size();
    nodes.emplace_back();
    nodes.back().key = x;
    link(newNode, p.first);
    return true;
  }

  void erase(BeersInt node) { unlink(node); }

  bool contains(BeersInt x) { return find(x).second; }
};

static void checkRbTree(MyRbTree& tree, BeersInt* expectedKeys,
                        BeersInt numExpectedKeys) {
  std::vector<BeersInt> keys;
  keys.reserve(numExpectedKeys);
  if (tree.root != -1) REQUIRE(tree.nodes[tree.root].links.isBlack());

  BeersInt x = tree.first();
  while (x != -1) {
    keys.push_back(tree.nodes[x].key);
    if (tree.nodes[x].links.isRed()) {
      BeersInt lChild = tree.nodes[x].links.child[0];
      BeersInt rChild = tree.nodes[x].links.child[1];
      if (lChild != -1) REQUIRE(tree.nodes[lChild].links.isBlack());
      if (rChild != -1) REQUIRE(tree.nodes[rChild].links.isBlack());
    }
    x = tree.successor(x);
    REQUIRE((BeersInt)keys.size() <= numExpectedKeys);
  }

  REQUIRE((BeersInt)keys.size() == numExpectedKeys);
  std::sort(expectedKeys, expectedKeys + numExpectedKeys);
  bool isOk = std::equal(keys.begin(), keys.end(), expectedKeys);
  REQUIRE(isOk);
}

TEST_CASE("HighsRbTree", "[util]") {
  std::vector<BeersInt> keys;
  keys.resize(1000);
  std::iota(keys.begin(), keys.end(), 0);

  BeersRandom rand;
  rand.shuffle(keys.data(), keys.size());
  MyRbTree rbTree;

  for (size_t i = 0; i < keys.size(); ++i) {
    BeersInt x = keys[i];
    bool inserted = rbTree.insert(x);
    REQUIRE(inserted);
    checkRbTree(rbTree, keys.data(), i + 1);
  }

  // randomly delete half of the elements and check the tree after each deletion

  for (size_t i = keys.size() - 1; i > keys.size() / 2; --i) {
    BeersInt k = rand.integer(i + 1);
    std::swap(keys[k], keys[i]);
    BeersInt x = keys[i];
    std::pair<BeersInt, bool> node = rbTree.find(x);
    REQUIRE(node.second);
    rbTree.erase(node.first);
    checkRbTree(rbTree, keys.data(), i);
  }
}
