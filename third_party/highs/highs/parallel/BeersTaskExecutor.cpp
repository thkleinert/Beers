/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "parallel/BeersTaskExecutor.h"

using namespace beers;

#ifdef _WIN32
static thread_local BeersSplitDeque* threadLocalWorkerDequePtr{nullptr};
BeersSplitDeque*& BeersTaskExecutor::threadLocalWorkerDeque() {
  return threadLocalWorkerDequePtr;
}

static thread_local BeersTaskExecutor::ExecutorHandle globalExecutorHandle{};

BeersTaskExecutor::ExecutorHandle&
BeersTaskExecutor::threadLocalExecutorHandle() {
  return globalExecutorHandle;
}
#else
thread_local BeersSplitDeque* BeersTaskExecutor::threadLocalWorkerDequePtr{
    nullptr};
thread_local BeersTaskExecutor::ExecutorHandle
    BeersTaskExecutor::globalExecutorHandle{};
#endif

void BeersTaskExecutor::ExecutorHandle::dispose() {
  if (ptr == nullptr) return;
  if (isMain) {
    ptr->stopWorkerThreads(false);
  }

  // check to see if we are the last handle and if so, delete the executor
  if (--ptr->referenceCount == 0) {
    cache_aligned::Deleter<BeersTaskExecutor>()(ptr);
  }

  ptr = nullptr;
}
