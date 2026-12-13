/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/AuxiliarySolve.h
 * @brief The `threads` value of a serial auxiliary Beers solve.
 *
 * The task scheduler is per thread: the thread that ran the outer solve and
 * every worker of its executor belong to one scheduler of -j threads.
 * Beers::run() refuses an instance whose `threads` option is neither 0 nor
 * that size -- kError before any work, and silent under output_flag=false.
 * A hard-coded threads=1 on an auxiliary LP therefore works at -j 1 and
 * fails on every call at -j >= 2: the lambda-cleanup LP and the SD root
 * aggregation probe ran dead this way in every multi-threaded run.
 *
 * Every auxiliary LP of the MIP layer is an object LP (BeersObjectLp)
 * with LpSettings::threads = LpThreads::kSerial; the object LP applies it
 * at each solve as `threads` = auxiliarySolveThreads() and parallel=off
 * (the former runAuxiliary()).  `threads` matches whatever scheduler the calling thread belongs to at the moment of
 * the solve, and parallel=off keeps the solve itself serial -- what the
 * threads=1 was for.  On a thread with no scheduler (a fresh std::thread)
 * threads=1 creates a private one-thread executor, exactly as before.
 */
#ifndef BEERS_MIP_AUXILIARY_SOLVE_H_
#define BEERS_MIP_AUXILIARY_SOLVE_H_

#include "parallel/BeersParallel.h"
#include "util/BeersInt.h"

namespace beers {
namespace mip {

// The `threads` value a serial auxiliary Beers must carry to run on the
// calling thread.
inline BeersInt auxiliarySolveThreads() {
  const int attached = beers::parallel::attached_num_threads();
  return attached > 0 ? (BeersInt)attached : 1;
}

}  // namespace mip
}  // namespace beers

#endif
