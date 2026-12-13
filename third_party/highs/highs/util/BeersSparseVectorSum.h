/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_SPARSE_VECTOR_SUM_H_
#define BEERS_SPARSE_VECTOR_SUM_H_

#include <algorithm>
#include <cassert>
#include <limits>
#include <vector>

#include "util/BeersCDouble.h"
#include "util/BeersInt.h"

class BeersSparseVectorSum {
 public:
  std::vector<BeersCDouble> values;
  std::vector<BeersInt> nonzeroinds;
  BeersSparseVectorSum() = default;

  BeersSparseVectorSum(BeersInt dimension) { setDimension(dimension); }

  void setDimension(BeersInt dimension) {
    values.resize(dimension);
    nonzeroinds.reserve(dimension);
  }

  void add(BeersInt index, double value) {
    assert(index >= 0 && index < (BeersInt)values.size());
    if (values[index] != 0.0) {
      values[index] += value;
    } else {
      values[index] = value;
      nonzeroinds.push_back(index);
    }

    if (values[index] == 0.0)
      values[index] = (std::numeric_limits<double>::min)();
  }

  void add(BeersInt index, BeersCDouble value) {
    if (values[index] != 0.0) {
      values[index] += value;
    } else {
      values[index] = value;
      nonzeroinds.push_back(index);
    }

    if (values[index] == 0.0)
      values[index] = (std::numeric_limits<double>::min)();
  }

  const std::vector<BeersInt>& getNonzeros() const { return nonzeroinds; }

  template <typename T = double>
  T getValue(BeersInt index) const {
    return static_cast<T>(values[index]);
  }

  void clear() {
    if (10 * nonzeroinds.size() < 3 * values.size())
      for (BeersInt i : nonzeroinds) values[i] = 0.0;
    else
      values.assign(values.size(), false);

    nonzeroinds.clear();
  }

  template <typename Pred>
  BeersInt partition(Pred&& pred) {
    return std::partition(nonzeroinds.begin(), nonzeroinds.end(), pred) -
           nonzeroinds.begin();
  }

  template <typename IsZero>
  void cleanup(IsZero&& isZero) {
    BeersInt numNz = static_cast<BeersInt>(nonzeroinds.size());

    for (BeersInt i = numNz - 1; i >= 0; --i) {
      BeersInt pos = nonzeroinds[i];
      double val = double(values[pos]);

      if (isZero(pos, val)) {
        values[pos] = 0.0;
        --numNz;
        std::swap(nonzeroinds[numNz], nonzeroinds[i]);
      }
    }

    nonzeroinds.resize(numNz);
  }
};

#endif
