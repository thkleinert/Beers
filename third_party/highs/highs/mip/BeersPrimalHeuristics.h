/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_PRIMAL_HEURISTICS_H_
#define BEERS_PRIMAL_HEURISTICS_H_

#include <atomic>
#include <limits>
#include <mutex>
#include <vector>

#include "lp_data/HStruct.h"
#include "lp_data/BeersLp.h"
#include "util/BeersRandom.h"

class BeersMipSolver;
class BeersMipWorker;
class BeersLpRelaxation;

class BeersPrimalHeuristics {
 private:
  const BeersMipSolver& mipsolver;
  std::vector<BeersInt> intcols;
  // The fixing-rate observations of all workers, merged in by
  // flushStatistics.  In the asynchronous tree a worker flushes them at a
  // plunge end while other workers' RENS/RINS read them
  // (determineTargetFixingRate), so both sides hold observationsMutex.
  double successObservations;
  BeersInt numSuccessObservations;
  double infeasObservations;
  BeersInt numInfeasObservations;
  mutable std::mutex observationsMutex;

  BeersRandom randgen;

 public:
  BeersPrimalHeuristics(BeersMipSolver& mipsolver);

  void setupIntCols();

  bool solveSubMip(BeersMipWorker& worker, BeersLp lp,
                   const BeersBasis& basis, double fixingRate,
                   std::vector<double> colLower, std::vector<double> colUpper,
                   BeersInt maxleaves, BeersInt maxnodes, BeersInt stallnodes,
                   double guessed_objective_bound = kBeersInf,
                   int64_t lp_iteration_limit = std::numeric_limits<int64_t>::max(),
                   const std::atomic<bool>* tree_stop = nullptr);

  double determineTargetFixingRate(BeersMipWorker& worker);

  void rootReducedCost(BeersMipWorker& worker);

  void RENS(BeersMipWorker& worker, const std::vector<double>& relaxationsol);

  void RINS(BeersMipWorker& worker, const std::vector<double>& relaxationsol);

  // Complementarity RINS (bilevel_clns, default on): pin the zero side of every
  // pair on which the incumbent `inc` and the root LP point `rootlp` agree,
  // leave the rest free, drop the least confident `unpin_frac` of those
  // pins, and search the restricted pair tree with BeersSearch in heuristic
  // mode (pair branching, propagation and the lambda-overlay all apply)
  // under a node limit and a time budget.  Returns bit 0 = improved the
  // incumbent, bit 1 = neighbourhood searched exhaustively.
  int complementarityLns(BeersMipWorker& worker,
                         const std::vector<double>& inc,
                         const std::vector<double>& rootlp,
                         int64_t node_limit, double time_budget,
                         double unpin_frac);

  void feasibilityPump(BeersMipWorker& worker);

  void centralRounding(BeersMipWorker& worker);

  void flushStatistics(BeersMipSolver& mipsolver, BeersMipWorker& worker);

  bool tryRoundedPoint(BeersMipWorker& worker, const std::vector<double>& point,
                       const int solution_source);

  bool linesearchRounding(BeersMipWorker& worker,
                          const std::vector<double>& point1,
                          const std::vector<double>& point2,
                          const int solution_source);

  void randomizedRounding(BeersMipWorker& worker,
                          const std::vector<double>& relaxationsol);

  void shifting(BeersMipWorker& worker,
                const std::vector<double>& relaxationsol);

  void ziRound(BeersMipWorker& worker,
               const std::vector<double>& relaxationsol);

  bool addIncumbent(const std::vector<double>& sol, double solobj,
                    const int solution_source, BeersMipWorker& worker);

  bool trySolution(const std::vector<double>& solution,
                   const int solution_source, BeersMipWorker& worker);

};

#endif
