/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file PresolveComponent.h
 * @brief The HiGHS class
 */
#ifndef PRESOLVE_PRESOLVE_COMPONENT_H_
#define PRESOLVE_PRESOLVE_COMPONENT_H_

// Not all necessary, but copied from Presolve.h to avoid non-Linux
// failures
#include <list>
#include <map>
#include <stack>
#include <string>
#include <utility>

#include "lp_data/BeersLp.h"
#include "presolve/BeersPostsolveStack.h"
#include "util/BeersComponent.h"
#include "util/BeersTimer.h"

// Class defining the Presolve Component to be used in HiGHS.
// What used to be in Presolve.h but allowing for further testing and dev.

// The structure of component is general, of the presolve component - presolve
// specific.

struct PresolveComponentData : public BeersComponentData {
  BeersLp reduced_lp_;
  presolve::BeersPostsolveStack postSolveStack;
  BeersSolution recovered_solution_;
  BeersBasis recovered_basis_;
  BeersPresolveLog presolve_log_;

  void clear() {
    is_valid = false;

    postSolveStack = presolve::BeersPostsolveStack();

    reduced_lp_.clear();
    recovered_solution_.clear();
    recovered_basis_.clear();
  }

  virtual ~PresolveComponentData() = default;
};

// BeersComponentInfo is a placeholder for details we want to query from outside
// of HiGHS like execution information. Times are recorded at the end of
// Beers::run()
struct PresolveComponentInfo : public BeersComponentInfo {
  BeersInt n_rows_removed = 0;
  BeersInt n_cols_removed = 0;
  BeersInt n_nnz_removed = 0;

  double presolve_time = 0;
  double postsolve_time = 0;

  virtual ~PresolveComponentInfo() = default;
};

class PresolveComponent : public BeersComponent {
 public:
  void clear() override;

  BeersStatus init(const BeersLp& lp, BeersTimer& timer, bool mip = false);

  BeersPresolveStatus run();
  // Matrix edits of the last run() (HPresolve::matrixEdits) and the limit
  // the next run() stops at (kBeersInf: none).
  double matrix_edits = 0.0;
  double matrix_edit_limit = kBeersInf;

  BeersLp& getReducedProblem() { return data_.reduced_lp_; }
  BeersPresolveLog& getPresolveLog() { return data_.presolve_log_; }

  PresolveComponentInfo info_;
  PresolveComponentData data_;
  const BeersOptions* options_;
  BeersTimer* timer;

  BeersPresolveStatus presolve_status_ = BeersPresolveStatus::kNotPresolved;
  BeersPostsolveStatus postsolve_status_ = BeersPostsolveStatus::kNotPresolved;

  virtual ~PresolveComponent() = default;
};
#endif
