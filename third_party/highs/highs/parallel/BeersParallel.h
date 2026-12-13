/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_PARALLEL_H_
#define BEERS_PARALLEL_H_

#include "parallel/BeersMutex.h"
#include "parallel/BeersTaskExecutor.h"

namespace beers {

namespace parallel {

using mutex = BeersMutex;

// The size of a scheduler started for threads = 0 (automatic).
inline int default_num_threads() {
#ifdef BEERS_NO_DEFAULT_THREADS
  return 1;
#else
  // hardware_concurrency() reads /sys on glibc (three syscalls);
  // this runs on every Beers::run() call, so query it once
  static const int default_threads =
      (std::thread::hardware_concurrency() + 1) / 2;
  return default_threads;
#endif
}

inline void initialize_scheduler(int numThreads = 0) {
  if (numThreads == 0) numThreads = default_num_threads();
  BeersTaskExecutor::initialize(numThreads);
}

inline int num_threads() {
  return BeersTaskExecutor::getThisWorkerDeque()->getNumWorkers();
}

// Size of the scheduler the calling thread belongs to, or 0 when it belongs
// to none (a fresh std::thread, or after shutdown).  Beers::run() on this
// thread succeeds only with threads = this value or 0; see
// AuxiliarySolve.h.
inline int attached_num_threads() {
  return BeersTaskExecutor::hasExecutor() ? num_threads() : 0;
}

inline int thread_num() {
  return BeersTaskExecutor::getThisWorkerDeque()->getOwnerId();
}

template <typename F>
void spawn(BeersSplitDeque* localDeque, F&& f) {
  localDeque->push(std::forward<F>(f));
}

template <typename F>
void spawn(F&& f) {
  spawn(BeersTaskExecutor::getThisWorkerDeque(), std::forward<F>(f));
}

inline void sync(BeersSplitDeque* localDeque) {
  std::pair<BeersSplitDeque::Status, BeersTask*> popResult = localDeque->pop();
  switch (popResult.first) {
    case BeersSplitDeque::Status::kEmpty:
      assert(false);
      // fall through
    case BeersSplitDeque::Status::kOverflown:
      // when the local deque is overflown the task has been executed during
      // spawn already
      break;
    case BeersSplitDeque::Status::kStolen:
      BeersTaskExecutor::sync_stolen_task(localDeque, popResult.second);
      break;
    case BeersSplitDeque::Status::kWork:
      popResult.second->run();
  }
}

inline void sync() { sync(BeersTaskExecutor::getThisWorkerDeque()); }
class TaskGroup {
  BeersSplitDeque* workerDeque;
  int dequeHead;

 public:
  TaskGroup() {
    workerDeque = BeersTaskExecutor::getThisWorkerDeque();
    dequeHead = workerDeque->getCurrentHead();
  }

  template <typename F>
  void spawn(F&& f) const {
    beers::parallel::spawn(workerDeque, std::forward<F>(f));
  }

  void sync() const {
    assert(workerDeque->getCurrentHead() > dequeHead);
    beers::parallel::sync(workerDeque);
  }

  void taskWait() const {
    while (workerDeque->getCurrentHead() > dequeHead)
      beers::parallel::sync(workerDeque);
  }

  void cancel() {
    for (int i = dequeHead; i < workerDeque->getCurrentHead(); ++i)
      workerDeque->cancelTask(i);
  }

  ~TaskGroup() noexcept(false) {
    cancel();

    // Setting the rootTask to null ensures that taskWait does not throw
    // exceptions, so that all tasks can be successfully completed before
    // destroying the object.
    BeersTask* prevRoot = workerDeque->setRootTask(nullptr);

    taskWait();

    // Reinstate the original rootTask and potentially throw exception.
    // dtor needs to be noexcept(false) for this to work.
    workerDeque->setRootTask(prevRoot);
    workerDeque->checkInterrupt();
  }
};

template <typename F>
void for_each(BeersInt start, BeersInt end, F&& f, BeersInt grainSize = 1) {
  if (end - start <= grainSize) {
    f(start, end);
  } else {
    TaskGroup tg;

    do {
      BeersInt split = (start + end) >> 1;
      tg.spawn([split, end, grainSize, &f]() {
        for_each(split, end, f, grainSize);
      });
      end = split;
    } while (end - start > grainSize);

    f(start, end);
    tg.taskWait();
  }
}

}  // namespace parallel

}  // namespace highs

#endif
