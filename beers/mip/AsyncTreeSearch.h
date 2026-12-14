/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/AsyncTreeSearch.h
 * @brief The asynchronous tree search of models with complementarity pairs
 * at two or more threads (AsyncTreeSearch).
 */
#ifndef BEERS_MIP_ASYNC_TREE_SEARCH_H_
#define BEERS_MIP_ASYNC_TREE_SEARCH_H_

#include <functional>

#include "beers/mip/TreeSearchDriver.h"

namespace beers {
namespace mip {

// The asynchronous tree search: the second tree of TreeSearchDriver::run,
// which hands a pair model's tree over to it once the serial search has
// opened enough nodes and the workers exist.  One object serves one hand-off;
// run() returns true when the tree ends in a restart (the driver's
// performRestart has run) and the caller must re-evaluate the root.
//
// The driver's incumbent restart check (TreeSearchDriver::run, which the
// serial loop runs too) comes in as its call and the three locals it shares
// with its caller: the log text of the check site, and whether the check
// touched the global domain or closed the tree.
class AsyncTreeSearch {
 public:
  AsyncTreeSearch(TreeSearchDriver& driver,
                  std::function<bool()> incumbentRestartDue,
                  const char*& check_site, bool& check_touched_domain,
                  bool& check_closed_tree);
  bool run();

 private:
  using RestartVote = TreeSearchDriver::RestartVote;

  TreeSearchDriver& driver_;
  // Same names as the driver members the tree reads.
  HighsMipSolver& mip_;
  HighsMipSolverData* mipdata_;
  const HighsOptions* options_mip_;
  HighsTimer& timer_;
  double& solution_objective_;
  const bool submip;
  highs::parallel::TaskGroup& tg;
  // The driver's incumbent restart check and its shared locals.
  std::function<bool()> incumbentRestartDue;
  const char*& check_site;
  bool& check_touched_domain;
  bool& check_closed_tree;
};

}  // namespace mip
}  // namespace beers

#endif
