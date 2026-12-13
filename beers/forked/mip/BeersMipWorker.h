/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/BeersMipWorker.h; modified for Beers.
#ifndef BEERS_MIP_WORKER_H_
#define BEERS_MIP_WORKER_H_

#include "mip/BeersConflictPool.h"
#include "mip/BeersCutPool.h"
#include "mip/BeersImplications.h"
#include "mip/BeersLpRelaxation.h"
#include "mip/BeersMipSolver.h"
#include "mip/BeersNodeQueue.h"
#include "mip/BeersPrimalHeuristics.h"
#include "mip/BeersPseudocost.h"
#include "mip/BeersSeparation.h"

class BeersSearch;
namespace beers {
class NodeRelaxation;
}

class BeersMipWorker {
 private:
  struct SepaStatistics {
    SepaStatistics() : numNeighbourhoodQueries(0), sepa_lp_iterations(0) {}

    int64_t numNeighbourhoodQueries;
    int64_t sepa_lp_iterations;
  };
  struct HeurStatistics {
    HeurStatistics()
        : total_repair_lp(0),
          total_repair_lp_feasible(0),
          total_repair_lp_iterations(0),
          lp_iterations(0) {
      successObservations = 0;
      numSuccessObservations = 0;
      infeasObservations = 0;
      numInfeasObservations = 0;
      max_submip_level = 0;
      termination_status_ = BeersModelStatus::kNotset;
    }

    int64_t total_repair_lp;
    int64_t total_repair_lp_feasible;
    int64_t total_repair_lp_iterations;
    int64_t lp_iterations;

    double successObservations;
    BeersInt numSuccessObservations;
    double infeasObservations;
    BeersInt numInfeasObservations;
    BeersInt max_submip_level;
    BeersModelStatus termination_status_;
  };
  const BeersMipSolver& mipsolver_;
  const BeersMipSolverData& mipdata_;

  BeersLpRelaxation* lp_;
  BeersDomain* globaldom_;
  BeersCutPool* cutpool_;
  BeersConflictPool* conflictpool_;
  BeersPseudocost* pseudocost_;

  bool heuristics_allowed;
  HeurStatistics heur_stats;
  SepaStatistics sepa_stats;

 public:
  std::unique_ptr<BeersSearch> search_ptr_;
  std::unique_ptr<BeersSeparation> sepa_ptr_;
  BeersNodeQueue nodequeue;

  double upper_bound;
  double upper_limit;
  double optimality_limit;

  std::vector<std::tuple<std::vector<double>, double, int>> solutions_;

  BeersRandom randgen;

  const BeersMipSolver& getMipSolver() const;

  // The search's node relaxation is the default over `lp`, or cloned from
  // `prototype` (a new worker of the parallel tree).  The relaxation the
  // options select is built only from a new root: resetSearch(kNewRoot).
  BeersMipWorker(const BeersMipSolver& mipsolver, BeersLpRelaxation* lp,
                 BeersDomain* domain, BeersCutPool* cutpool,
                 BeersConflictPool* conflictpool, BeersPseudocost* pseudocost,
                 const beers::NodeRelaxation* prototype = nullptr);

  ~BeersMipWorker();

  // Where a recreated search's node relaxation comes from: built from a new
  // root (the first tree after the root, or after a restart), or cloned
  // from the search it replaces (same root).
  enum class SearchOrigin { kNewRoot, kSameRoot };
  void resetSearch(SearchOrigin origin);

  void resetSepa();

  BeersDomain& getGlobalDomain() const { return *globaldom_; }

  void setGlobalDomain(BeersDomain* globaldom) { globaldom_ = globaldom; }

  BeersPseudocost& getPseudocost() const { return *pseudocost_; }

  void setPseudocost(BeersPseudocost* pseudocost) { pseudocost_ = pseudocost; }

  BeersConflictPool& getConflictPool() const { return *conflictpool_; }

  void setConflictPool(BeersConflictPool* conflictpool) {
    conflictpool_ = conflictpool;
  }

  BeersCutPool& getCutPool() const { return *cutpool_; }

  void setCutPool(BeersCutPool* cutpool) { cutpool_ = cutpool; }

  BeersLpRelaxation& getLpRelaxation() const { return *lp_; }

  void setLpRelaxation(BeersLpRelaxation* lp) { lp_ = lp; }

  bool addIncumbent(const std::vector<double>& sol, double solobj,
                    int solution_source, bool* rejected = nullptr);
  // Lowers this worker's limits to a point that improves on them and passes
  // the original-space check; sets *rejected when the check fails.
  void lowerLimits(const std::vector<double>& sol, double solobj,
                   bool* rejected);

  std::pair<bool, double> transformNewIntegerFeasibleSolution(
      const std::vector<double>& sol) const;

  bool trySolution(const std::vector<double>& solution, int solution_source);

  void setAllowHeuristics(const bool allowed) { heuristics_allowed = allowed; }

  bool getAllowHeuristics() const { return heuristics_allowed; }

  int64_t& getNumNeighbourhoodQueries() {
    return sepa_stats.numNeighbourhoodQueries;
  }

  int64_t& getSepaLpIterations() { return sepa_stats.sepa_lp_iterations; }

  void resetSepaStats();

  void updateHeurStatsLpIters(int64_t lp_iters, int64_t total_repair_lp,
                              int64_t total_repair_lp_feasible,
                              int64_t total_repair_lp_iters);

  void updateHeurStatsInfeasObservations(double fixingRate);

  void updateHeurStatsSuccessObservations(double fixingRate);

  int64_t& getHeurLpIterations() { return heur_stats.lp_iterations; }

  BeersInt& getHeurNumSuccessObservations() {
    return heur_stats.numSuccessObservations;
  }

  BeersInt& getHeurNumInfeasObservations() {
    return heur_stats.numInfeasObservations;
  }

  double& getHeurSuccessObservations() {
    return heur_stats.successObservations;
  }

  double& getHeurInfeasObservations() { return heur_stats.infeasObservations; }

  void setHeurTerminationStatus(BeersModelStatus status) {
    heur_stats.termination_status_ = status;
  }

  bool terminatorTerminated() const {
    return heur_stats.termination_status_ != BeersModelStatus::kNotset;
  }

  void updateHeurStatsMaxSubMipLevel(BeersInt new_level) {
    heur_stats.max_submip_level =
        std::max(new_level, heur_stats.max_submip_level);
  }

  void getHeurStatsValues(
      int64_t& total_repair_lp, int64_t& total_repair_lp_feasible,
      int64_t& total_repair_lp_iterations, int64_t& lp_iterations,
      double& successObservations, BeersInt& numSuccessObservations,
      double& infeasObservations, BeersInt& numInfeasObservations,
      BeersInt& max_submip_level, BeersModelStatus& termination_status) const;

  void resetHeurStats();
};

#endif
