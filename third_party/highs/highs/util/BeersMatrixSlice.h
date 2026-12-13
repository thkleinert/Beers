/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/BeersMatrixSlice.h
 * @brief Provides a uniform interface to iterate rows and columns in different
 * underlying matrix storage formats
 */

#ifndef UTIL_BEERS_MATRIX_SLICE_H_
#define UTIL_BEERS_MATRIX_SLICE_H_

#include <cstddef>
#include <iterator>
#include <vector>

#include "util/BeersInt.h"

template <typename StorageFormat>
class BeersMatrixSlice;

struct BeersEmptySlice;
struct BeersCompressedSlice;
struct BeersIndexedSlice;
struct BeersTripletListSlice;
struct BeersTripletTreeSliceInOrder;
struct BeersTripletTreeSlicePreOrder;
struct BeersTripletPositionSlice;

class BeersSliceNonzero {
  template <typename>
  friend class BeersMatrixSlice;

 private:
  const BeersInt* index_;
  const double* value_;

 public:
  BeersSliceNonzero() = default;
  BeersSliceNonzero(const BeersInt* index, const double* value)
      : index_(index), value_(value) {}
  BeersInt index() const { return *index_; }
  double value() const { return *value_; }
};

template <>
class BeersMatrixSlice<BeersEmptySlice> {
 public:
  using iterator = const BeersSliceNonzero*;
  static constexpr const BeersSliceNonzero* begin() { return nullptr; }
  static constexpr const BeersSliceNonzero* end() { return nullptr; }
};

template <>
class BeersMatrixSlice<BeersCompressedSlice> {
  const BeersInt* index;
  const double* value;
  BeersInt len;

 public:
  class iterator {
    BeersSliceNonzero pos_;

   public:
    using iterator_category = std::forward_iterator_tag;
    using value_type = BeersSliceNonzero;
    using difference_type = std::ptrdiff_t;
    using pointer = const BeersSliceNonzero*;
    using reference = const BeersSliceNonzero&;

    iterator(const BeersInt* index, const double* value) : pos_(index, value) {}
    iterator() = default;

    iterator operator++(int) {
      iterator prev = *this;
      ++pos_.index_;
      ++pos_.value_;
      return prev;
    }
    iterator& operator++() {
      ++pos_.index_;
      ++pos_.value_;
      return *this;
    }
    reference operator*() const { return pos_; }
    pointer operator->() const { return &pos_; }
    iterator operator+(difference_type v) const {
      iterator i = *this;
      i.pos_.index_ += v;
      i.pos_.value_ += v;
      return i;
    }

    bool operator==(const iterator& rhs) const {
      return pos_.index_ == rhs.pos_.index_;
    }
    bool operator!=(const iterator& rhs) const {
      return pos_.index_ != rhs.pos_.index_;
    }
  };

  BeersMatrixSlice(const BeersInt* index_, const double* value_, BeersInt len_)
      : index(index_), value(value_), len(len_) {}
  iterator begin() const { return iterator{index, value}; }
  iterator end() const { return iterator{index + len, nullptr}; }
};

template <>
class BeersMatrixSlice<BeersIndexedSlice> {
  const BeersInt* index;
  const double* denseValues;
  BeersInt len;

 public:
  class iterator {
    BeersSliceNonzero pos_;
    const double* denseValues;

   public:
    using iterator_category = std::forward_iterator_tag;
    using value_type = BeersSliceNonzero;
    using difference_type = std::ptrdiff_t;
    using pointer = const BeersSliceNonzero*;
    using reference = const BeersSliceNonzero&;

    iterator(const BeersInt* index_, const double* denseValues_)
        : pos_(index_, denseValues_), denseValues(denseValues_) {}
    iterator() = default;

    iterator operator++(int) {
      iterator prev = *this;
      ++pos_.index_;
      return prev;
    }
    iterator& operator++() {
      ++pos_.index_;
      return *this;
    }
    reference operator*() {
      pos_.value_ = &denseValues[*pos_.index_];
      return pos_;
    }
    pointer operator->() {
      pos_.value_ = &denseValues[*pos_.index_];
      return &pos_;
    }
    iterator operator+(difference_type v) const {
      iterator i = *this;

      while (v > 0) {
        --v;
        ++i;
      }

      return i;
    }

    bool operator==(const iterator& rhs) const {
      return pos_.index_ == rhs.pos_.index_;
    }
    bool operator!=(const iterator& rhs) const {
      return pos_.index_ != rhs.pos_.index_;
    }
  };

  BeersMatrixSlice(const BeersInt* index, const double* denseValues,
                   BeersInt len)
      : index(index), denseValues(denseValues), len(len) {}
  iterator begin() const { return iterator{index, denseValues}; }
  iterator end() const { return iterator{index + len, nullptr}; }
};

template <>
class BeersMatrixSlice<BeersTripletListSlice> {
  const BeersInt* nodeIndex;
  const double* nodeValue;
  const BeersInt* nodeNext;
  BeersInt head;

 public:
  class iterator {
    BeersSliceNonzero pos_;
    const BeersInt* nodeNext;
    BeersInt currentNode;

   public:
    using iterator_category = std::forward_iterator_tag;
    using value_type = BeersSliceNonzero;
    using difference_type = std::ptrdiff_t;
    using pointer = const BeersSliceNonzero*;
    using reference = const BeersSliceNonzero&;

    iterator(BeersInt node) : pos_(), nodeNext(nullptr), currentNode(node) {}
    iterator(const BeersInt* nodeIndex, const double* nodeValue,
             const BeersInt* nodeNext, BeersInt node)
        : pos_(node == -1 ? nullptr : nodeIndex + node,
               node == -1 ? nullptr : nodeValue + node),
          nodeNext(nodeNext),
          currentNode(node) {}
    iterator() = default;

    iterator& operator++() {
      pos_.index_ -= currentNode;
      pos_.value_ -= currentNode;
      currentNode = nodeNext[currentNode];
      pos_.index_ += currentNode;
      pos_.value_ += currentNode;
      return *this;
    }
    iterator operator++(int) {
      iterator prev = *this;
      ++(*this);
      return prev;
    }
    reference operator*() { return pos_; }
    pointer operator->() { return &pos_; }
    iterator operator+(difference_type v) const {
      iterator i = *this;

      while (v > 0) {
        --v;
        ++i;
      }

      return i;
    }

    BeersInt position() const { return currentNode; }

    bool operator==(const iterator& rhs) const {
      return currentNode == rhs.currentNode;
    }
    bool operator!=(const iterator& rhs) const {
      return currentNode != rhs.currentNode;
    }
  };

  BeersMatrixSlice(const BeersInt* nodeIndex, const double* nodeValue,
                   const BeersInt* nodeNext, BeersInt head)
      : nodeIndex(nodeIndex),
        nodeValue(nodeValue),
        nodeNext(nodeNext),
        head(head) {}
  iterator begin() const {
    return iterator{nodeIndex, nodeValue, nodeNext, head};
  }
  iterator end() const { return iterator{-1}; }
};

template <>
class BeersMatrixSlice<BeersTripletTreeSlicePreOrder> {
  const BeersInt* nodeIndex;
  const double* nodeValue;
  const BeersInt* nodeLeft;
  const BeersInt* nodeRight;
  BeersInt root;

 public:
  class iterator {
    BeersSliceNonzero pos_;
    const BeersInt* nodeLeft;
    const BeersInt* nodeRight;
    std::vector<BeersInt> stack;
    BeersInt currentNode;

   public:
    using iterator_category = std::forward_iterator_tag;
    using value_type = BeersSliceNonzero;
    using difference_type = std::ptrdiff_t;
    using pointer = const BeersSliceNonzero*;
    using reference = const BeersSliceNonzero&;

    iterator(BeersInt node)
        : pos_(), nodeLeft(nullptr), nodeRight(nullptr), currentNode(node) {}
    iterator(const BeersInt* nodeIndex, const double* nodeValue,
             const BeersInt* nodeLeft, const BeersInt* nodeRight, BeersInt node)
        : pos_(nodeIndex + node, nodeValue + node),
          nodeLeft(nodeLeft),
          nodeRight(nodeRight),
          currentNode(node) {
      stack.reserve(16);
      stack.push_back(-1);
    }
    iterator() = default;

    iterator& operator++() {
      BeersInt offset = -currentNode;
      if (nodeLeft[currentNode] != -1) {
        if (nodeRight[currentNode] != -1)
          stack.push_back(nodeRight[currentNode]);
        currentNode = nodeLeft[currentNode];
      } else if (nodeRight[currentNode] != -1) {
        currentNode = nodeRight[currentNode];
      } else {
        currentNode = stack.back();
        stack.pop_back();
      }
      offset += currentNode;
      pos_.index_ += offset;
      pos_.value_ += offset;
      return *this;
    }

    iterator operator++(int) {
      iterator prev = *this;
      ++(*this);
      return prev;
    }
    reference operator*() { return pos_; }
    pointer operator->() { return &pos_; }
    iterator operator+(difference_type v) const {
      iterator i = *this;

      while (v > 0) {
        --v;
        ++i;
      }

      return i;
    }

    BeersInt position() const { return currentNode; }

    bool operator==(const iterator& rhs) const {
      return currentNode == rhs.currentNode;
    }
    bool operator!=(const iterator& rhs) const {
      return currentNode != rhs.currentNode;
    }
  };

  BeersMatrixSlice(const BeersInt* nodeIndex, const double* nodeValue,
                   const BeersInt* nodeLeft, const BeersInt* nodeRight,
                   BeersInt root)
      : nodeIndex(nodeIndex),
        nodeValue(nodeValue),
        nodeLeft(nodeLeft),
        nodeRight(nodeRight),
        root(root) {}

  iterator end() const { return iterator{-1}; }
  iterator begin() const {
    // avoid allocation if there are no elements
    if (root == -1) return end();
    return iterator{nodeIndex, nodeValue, nodeLeft, nodeRight, root};
  }
};

template <>
class BeersMatrixSlice<BeersTripletTreeSliceInOrder> {
  const BeersInt* nodeIndex;
  const double* nodeValue;
  const BeersInt* nodeLeft;
  const BeersInt* nodeRight;
  BeersInt root;

 public:
  class iterator {
    BeersSliceNonzero pos_;
    const BeersInt* nodeLeft;
    const BeersInt* nodeRight;
    std::vector<BeersInt> stack;
    BeersInt currentNode;

   public:
    using iterator_category = std::forward_iterator_tag;
    using value_type = BeersSliceNonzero;
    using difference_type = std::ptrdiff_t;
    using pointer = const BeersSliceNonzero*;
    using reference = const BeersSliceNonzero&;

    iterator(BeersInt node)
        : pos_(), nodeLeft(nullptr), nodeRight(nullptr), currentNode(node) {}
    iterator(const BeersInt* nodeIndex, const double* nodeValue,
             const BeersInt* nodeLeft, const BeersInt* nodeRight, BeersInt node)
        : pos_(nodeIndex, nodeValue),
          nodeLeft(nodeLeft),
          nodeRight(nodeRight),
          currentNode(node) {
      stack.reserve(16);
      stack.push_back(-1);
      if (currentNode == -1) return;
      while (nodeLeft[currentNode] != -1) {
        stack.push_back(currentNode);
        currentNode = nodeLeft[currentNode];
      }

      pos_.index_ += currentNode;
      pos_.value_ += currentNode;
    }
    iterator() = default;

    iterator& operator++() {
      BeersInt offset = -currentNode;
      if (nodeRight[currentNode] != -1) {
        currentNode = nodeRight[currentNode];
        while (nodeLeft[currentNode] != -1) {
          stack.push_back(currentNode);
          currentNode = nodeLeft[currentNode];
        }
      } else {
        currentNode = stack.back();
        stack.pop_back();
      }
      offset += currentNode;
      pos_.index_ += offset;
      pos_.value_ += offset;
      return *this;
    }

    iterator operator++(int) {
      iterator prev = *this;
      ++(*this);
      return prev;
    }
    reference operator*() { return pos_; }
    pointer operator->() { return &pos_; }
    iterator operator+(difference_type v) const {
      iterator i = *this;

      while (v > 0) {
        --v;
        ++i;
      }

      return i;
    }

    BeersInt position() const { return currentNode; }

    bool operator==(const iterator& rhs) const {
      return currentNode == rhs.currentNode;
    }
    bool operator!=(const iterator& rhs) const {
      return currentNode != rhs.currentNode;
    }
  };

  BeersMatrixSlice(const BeersInt* nodeIndex, const double* nodeValue,
                   const BeersInt* nodeLeft, const BeersInt* nodeRight,
                   BeersInt root)
      : nodeIndex(nodeIndex),
        nodeValue(nodeValue),
        nodeLeft(nodeLeft),
        nodeRight(nodeRight),
        root(root) {}

  iterator end() const { return iterator{-1}; }
  iterator begin() const {
    // avoid allocation if there are no elements
    if (root == -1) return end();
    return iterator{nodeIndex, nodeValue, nodeLeft, nodeRight, root};
  }
};

template <>
class BeersMatrixSlice<BeersTripletPositionSlice> {
  const BeersInt* nodeIndex;
  const double* nodeValue;
  const BeersInt* nodePositions;
  BeersInt len;

 public:
  class iterator {
    BeersSliceNonzero pos_;
    const BeersInt* node;
    BeersInt currentNode;

   public:
    using iterator_category = std::forward_iterator_tag;
    using value_type = BeersSliceNonzero;
    using difference_type = std::ptrdiff_t;
    using pointer = const BeersSliceNonzero*;
    using reference = const BeersSliceNonzero&;

    iterator(const BeersInt* node) : pos_(), node(node), currentNode(0) {}
    iterator(const BeersInt* nodeIndex, const double* nodeValue,
             const BeersInt* node)
        : pos_(nodeIndex, nodeValue), node(node), currentNode(0) {}
    iterator() = default;

    iterator& operator++() {
      ++node;
      return *this;
    }

    iterator operator++(int) {
      iterator prev = *this;
      ++(*this);
      return prev;
    }
    reference operator*() {
      BeersInt offset = -currentNode + *node;
      currentNode = *node;
      pos_.index_ += offset;
      pos_.value_ += offset;
      return pos_;
    }
    pointer operator->() {
      BeersInt offset = -currentNode + *node;
      currentNode = *node;
      pos_.index_ += offset;
      pos_.value_ += offset;
      return &pos_;
    }
    iterator operator+(difference_type v) const {
      iterator i = *this;
      i.node += v;
      return i;
    }

    BeersInt position() const { return currentNode; }

    bool operator==(const iterator& rhs) const { return node == rhs.node; }

    bool operator!=(const iterator& rhs) const { return node != rhs.node; }
  };

  BeersMatrixSlice(const BeersInt* nodeIndex, const double* nodeValue,
                   const BeersInt* nodePositions, BeersInt len)
      : nodeIndex(nodeIndex),
        nodeValue(nodeValue),
        nodePositions(nodePositions),
        len(len) {}

  iterator begin() const {
    return iterator{nodeIndex, nodeValue, nodePositions};
  }

  iterator end() const { return iterator{nodePositions + len}; }
};

struct BeersEmptySlice : public BeersMatrixSlice<BeersEmptySlice> {
  using BeersMatrixSlice<BeersEmptySlice>::BeersMatrixSlice;
};
struct BeersCompressedSlice : public BeersMatrixSlice<BeersCompressedSlice> {
  using BeersMatrixSlice<BeersCompressedSlice>::BeersMatrixSlice;
};
struct BeersIndexedSlice : public BeersMatrixSlice<BeersIndexedSlice> {
  using BeersMatrixSlice<BeersIndexedSlice>::BeersMatrixSlice;
};
struct BeersTripletListSlice : public BeersMatrixSlice<BeersTripletListSlice> {
  using BeersMatrixSlice<BeersTripletListSlice>::BeersMatrixSlice;
};
struct BeersTripletTreeSliceInOrder
    : public BeersMatrixSlice<BeersTripletTreeSliceInOrder> {
  using BeersMatrixSlice<BeersTripletTreeSliceInOrder>::BeersMatrixSlice;
};
struct BeersTripletTreeSlicePreOrder
    : public BeersMatrixSlice<BeersTripletTreeSlicePreOrder> {
  using BeersMatrixSlice<BeersTripletTreeSlicePreOrder>::BeersMatrixSlice;
};
struct BeersTripletPositionSlice
    : public BeersMatrixSlice<BeersTripletPositionSlice> {
  using BeersMatrixSlice<BeersTripletPositionSlice>::BeersMatrixSlice;
};

#endif
