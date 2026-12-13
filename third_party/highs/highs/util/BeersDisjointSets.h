/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_UTIL_DISJOINT_SETS_H_
#define BEERS_UTIL_DISJOINT_SETS_H_

#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iterator>
#include <memory>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>

#include "util/BeersInt.h"

template <bool kMinimalRepresentative = false>
class BeersDisjointSets {
  std::vector<BeersInt> sizes;
  std::vector<BeersInt> sets;
  std::vector<BeersInt> linkCompressionStack;

 public:
  BeersDisjointSets() = default;
  BeersDisjointSets(BeersInt numItems) { reset(numItems); }

  void reset(BeersInt numItems) {
    sizes.assign(numItems, 1);
    sets.resize(numItems);
    std::iota(sets.begin(), sets.end(), 0);
  }

  BeersInt getSet(BeersInt item) {
    assert(item >= 0 && item < (BeersInt)sets.size());
    BeersInt repr = sets[item];
    assert(repr >= 0 && repr < (BeersInt)sets.size());

    if (repr != sets[repr]) {
      do {
        linkCompressionStack.push_back(item);
        item = repr;
        repr = sets[repr];
      } while (repr != sets[repr]);

      do {
        BeersInt i = linkCompressionStack.back();
        linkCompressionStack.pop_back();
        sets[i] = repr;
      } while (!linkCompressionStack.empty());

      sets[item] = repr;
    }

    return repr;
  }

  BeersInt getSetSize(BeersInt set) const {
    assert(sets[set] == set);
    return sizes[set];
  }

  void merge(BeersInt item1, BeersInt item2) {
    assert(item1 >= 0 && item1 < (BeersInt)sets.size());
    assert(item2 >= 0 && item2 < (BeersInt)sets.size());

    BeersInt repr1 = getSet(item1);
    assert(sets[repr1] == repr1);
    assert(repr1 >= 0 && repr1 < (BeersInt)sets.size());

    BeersInt repr2 = getSet(item2);
    assert(sets[repr2] == repr2);
    assert(repr2 >= 0 && repr2 < (BeersInt)sets.size());
    assert(sizes.size() == sets.size());

    if (repr1 == repr2) return;

    if (kMinimalRepresentative) {
      if (repr2 > repr1) {
        sets[repr2] = repr1;
        sizes[repr1] += sizes[repr2];
      } else {
        sets[repr1] = repr2;
        sizes[repr2] += sizes[repr1];
      }
    } else {
      if (sizes[repr1] > sizes[repr2]) {
        sets[repr2] = repr1;
        sizes[repr1] += sizes[repr2];
      } else {
        sets[repr1] = repr2;
        sizes[repr2] += sizes[repr1];
      }
    }
  }
};

#endif
