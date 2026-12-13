/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file simplex/BeersLpSolverObject.h
 * @brief Collection of class instances required to solve an LP
 */
#ifndef LP_DATA_BEERS_LP_SOLVER_OBJECT_H_
#define LP_DATA_BEERS_LP_SOLVER_OBJECT_H_

#include "lp_data/BeersInfo.h"
#include "lp_data/BeersOptions.h"
#include "lp_data/BeersSimplexSolver.h"
#include "simplex/HEkk.h"

class BeersLpSolverObject {
 public:
  BeersLpSolverObject(BeersLp& lp, BeersBasis& basis, BeersSolution& solution,
                      BeersInfo& beers_info, HEkk& ekk_instance,
                      BeersSimplexSolver& simplex, BeersCallback& callback,
                      BeersOptions& options, BeersTimer& timer)
      : lp_(lp),
        basis_(basis),
        solution_(solution),
        beers_info_(beers_info),
        ekk_instance_(ekk_instance),
        simplex_(simplex),
        callback_(callback),
        options_(options),
        timer_(timer) {}

  BeersLp& lp_;
  BeersBasis& basis_;
  BeersSolution& solution_;
  BeersInfo& beers_info_;
  // The built-in simplex's instance; solves reach it only through
  // simplex_
  HEkk& ekk_instance_;
  // The object's simplex solver: every simplex solve goes through it
  BeersSimplexSolver& simplex_;
  BeersCallback& callback_;
  BeersOptions& options_;
  BeersTimer& timer_;
  BeersProfiling* profiling_ = nullptr;
  BeersModelStatus model_status_ = BeersModelStatus::kNotset;
  // What the object's simplex solve is for (Beers::callSolveLp)
  BeersSimplexSolveKind simplex_solve_kind_ = BeersSimplexSolveKind::kIncumbent;
  // Beers::setIpmBasisCleanup: false leaves an unwelcome interior point
  // status without the simplex clean-up.
  bool ipm_basis_cleanup_ = true;
  void setProfiling(BeersProfiling* profiling) {
    assert(profiling);
    profiling_ = profiling;
  }
};

#endif  // LP_DATA_BEERS_LP_SOLVER_OBJECT_H_
