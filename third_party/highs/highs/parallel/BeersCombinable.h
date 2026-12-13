/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef BEERS_COMBINABLE_H_
#define BEERS_COMBINABLE_H_

#include <functional>

#include "parallel/BeersCacheAlign.h"
#include "parallel/BeersTaskExecutor.h"

template <typename T, typename FConstruct_ = std::function<T(void)>>
class BeersCombinable {
  FConstruct_ construct_;
  struct PaddedData {
    alignas(beers::cache_aligned::alignment()) bool initialized_;
    T data_;
  };
  int numThreads;
  beers::cache_aligned::unique_ptr<PaddedData[]> threadCopies_;

 public:
  BeersCombinable()
      : construct_([]() { return T(); }),
        numThreads(BeersTaskExecutor::getNumWorkerThreads()),
        threadCopies_(
            beers::cache_aligned::make_unique_array<PaddedData>(numThreads)) {
    for (int i = 0; i < numThreads; ++i) threadCopies_[i].initialized_ = false;
  }

  template <typename FConstruct>
  BeersCombinable(FConstruct&& fConstruct)
      : construct_(std::forward<FConstruct>(fConstruct)),
        numThreads(BeersTaskExecutor::getNumWorkerThreads()),
        threadCopies_(
            beers::cache_aligned::make_unique_array<PaddedData>(numThreads)) {
    for (int i = 0; i < numThreads; ++i) threadCopies_[i].initialized_ = false;
  }

  BeersCombinable<T, FConstruct_>& operator=(
      BeersCombinable<T, FConstruct_>&&) = default;
  BeersCombinable(BeersCombinable<T, FConstruct_>&&) = default;

  void clear() {
    for (int i = 0; i < numThreads; ++i) {
      if (threadCopies_[i].initialized_) {
        threadCopies_[i].initialized_ = false;
        threadCopies_[i].data_.~T();
      }
    }
  }

  T& local() {
    int threadId = BeersTaskExecutor::getThisWorkerDeque()->getOwnerId();
    if (!threadCopies_[threadId].initialized_) {
      threadCopies_[threadId].initialized_ = true;
      new (&threadCopies_[threadId].data_) T(construct_());
    }

    return threadCopies_[threadId].data_;
  }

  const T& local() const {
    int threadId = BeersTaskExecutor::getThisWorkerDeque()->getOwnerId();
    if (!threadCopies_[threadId].initialized_) {
      threadCopies_[threadId].initialized_ = true;
      new (&threadCopies_[threadId].data_) T(construct_());
    }

    return threadCopies_[threadId].data_;
  }

  template <typename FCombine>
  void combine_each(FCombine&& combine) {
    for (int i = 0; i < numThreads; ++i)
      if (threadCopies_[i].initialized_) combine(threadCopies_[i].data_);
  }

  template <typename FCombine>
  T combine(FCombine&& combine) {
    T combined;
    int i;
    for (i = 0; i < numThreads; ++i) {
      if (threadCopies_[i].initialized_) {
        combined = std::move(threadCopies_[i].data_);
        break;
      }
    }

    for (++i; i < numThreads; ++i) {
      if (threadCopies_[i].initialized_) {
        combined =
            combine(std::move(combined), std::move(threadCopies_[i].data_));
        break;
      }
    }

    return combined;
  }

  ~BeersCombinable() {
    if (threadCopies_) clear();
  }
};

template <typename U, typename FConstruct>
BeersCombinable<U, FConstruct> makeBeersCombinable(FConstruct&& fconstruct) {
  return BeersCombinable<U, FConstruct>(std::forward<FConstruct>(fconstruct));
}

#endif
