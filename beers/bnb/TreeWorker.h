// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsMipWorker.h; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_BNB_TREE_WORKER_H_
#define BEERS_BNB_TREE_WORKER_H_

#include "mip/HighsConflictPool.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/NodeQueue.h"
#include "mip/HighsPrimalHeuristics.h"
#include "mip/HighsPseudocost.h"
#include "beers/bnb/CutSeparation.h"

class NodeSearch;
#include "beers/bnb/Forward.h"

class TreeWorker {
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
      termination_status_ = HighsModelStatus::kNotset;
    }

    int64_t total_repair_lp;
    int64_t total_repair_lp_feasible;
    int64_t total_repair_lp_iterations;
    int64_t lp_iterations;

    double successObservations;
    HighsInt numSuccessObservations;
    double infeasObservations;
    HighsInt numInfeasObservations;
    HighsInt max_submip_level;
    HighsModelStatus termination_status_;
  };
  const BranchAndBound& mipsolver_;
  const BranchAndBoundData& mipdata_;

  LpRelaxation* lp_;
  VariableDomain* globaldom_;
  HighsCutPool* cutpool_;
  HighsConflictPool* conflictpool_;
  HighsPseudocost* pseudocost_;

  bool heuristics_allowed;
  HeurStatistics heur_stats;
  SepaStatistics sepa_stats;

 public:
  std::unique_ptr<NodeSearch> search_ptr_;
  std::unique_ptr<CutSeparation> sepa_ptr_;
  NodeQueue nodequeue;

  double upper_bound;
  double upper_limit;
  double optimality_limit;

  // The stock heuristic call this worker runs (beers::bnb::
  // StockHeuristicScope): what its sub-MIPs may still spend, in LP work
  // units (+inf: no ledger cap); the work of its sub-MIPs
  // (beers::util::mip_solve_work); the LP iterations its sub-MIPs booked
  // into the worker's heuristic count; and the LP iterations of the LPs of
  // its rounding steps (tryRoundedPoint, randomizedRounding), which do not
  // enter that count.  Written on this worker's thread, by
  // HighsPrimalHeuristics through the members below.
  double heur_call_tick_cap = kHighsInf;
  double heur_call_work = 0.0;
  int64_t heur_call_submip_iters = 0;
  int64_t heur_call_lp_iters = 0;
  // A sub-MIP's LP iteration limit under the call's cap: `limit`, lowered to
  // what the cap has left on a sub-MIP of `nnz` nonzeros.
  int64_t heurCallIterationLimit(int64_t limit, double nnz) const;
  // A sub-MIP of the call ended: its price (beers::util::mip_solve_work of
  // its joint-LP ticks and its LP iterations, repair LPs included) is
  // booked and taken off the cap.
  void bookHeurCallSubMip(double joint_lp_ticks, double lp_iterations,
                          double nnz);
  // Work of the call in ticks, booked and taken off the cap.
  void bookHeurCallWork(double ticks);
  // The call has used up its cap: it starts no further sub-MIP.
  bool heurCallCapUsed() const { return heur_call_tick_cap <= 0.0; }

  // The points for the serial acceptance at the next sync
  // (BranchAndBoundData::syncSolutions).  taken_objective: the objective of a
  // point that lowered this worker's limits; -inf for a point that did not
  // and is buffered because only the serial acceptance can repair it.
  struct BufferedSolution {
    std::vector<double> point;
    double objective;
    int source;
    double taken_objective;
  };
  std::vector<BufferedSolution> solutions_;

  HighsRandom randgen;

  const BranchAndBound& getMipSolver() const;

  // The search's node relaxation is the default over `lp`, or cloned from
  // `prototype` (a new worker of the parallel tree).  The relaxation the
  // options select is built only from a new root: resetSearch(kNewRoot).
  TreeWorker(const BranchAndBound& mipsolver, LpRelaxation* lp,
                 VariableDomain* domain, HighsCutPool* cutpool,
                 HighsConflictPool* conflictpool, HighsPseudocost* pseudocost,
                 const beers::NodeRelaxation* prototype = nullptr);

  ~TreeWorker();

  // Where a recreated search's node relaxation comes from: built from a new
  // root (the first tree after the root, or after a restart), or cloned
  // from the search it replaces (same root).
  enum class SearchOrigin { kNewRoot, kSameRoot };
  void resetSearch(SearchOrigin origin);

  void resetSepa();

  VariableDomain& getGlobalDomain() const { return *globaldom_; }

  void setGlobalDomain(VariableDomain* globaldom) { globaldom_ = globaldom; }

  HighsPseudocost& getPseudocost() const { return *pseudocost_; }

  void setPseudocost(HighsPseudocost* pseudocost) { pseudocost_ = pseudocost; }

  HighsConflictPool& getConflictPool() const { return *conflictpool_; }

  void setConflictPool(HighsConflictPool* conflictpool) {
    conflictpool_ = conflictpool;
  }

  HighsCutPool& getCutPool() const { return *cutpool_; }

  void setCutPool(HighsCutPool* cutpool) { cutpool_ = cutpool; }

  LpRelaxation& getLpRelaxation() const { return *lp_; }

  void setLpRelaxation(LpRelaxation* lp) { lp_ = lp; }

  // `rejected`, when given, is set to true when the point improves but the
  // worker does not take it.  leaf_retried: the point is a tree leaf's,
  // and the caller re-solves a rejected one at a tight tolerance.
  bool addIncumbent(const std::vector<double>& sol, double solobj,
                    int solution_source, bool* rejected = nullptr,
                    bool leaf_retried = false);

  // What a worker makes of a point: taken as its incumbent; no better than
  // the reference objective; infeasible in the original space; or better only
  // by a tolerance-sized gain (BranchAndBoundData::toleranceSizedGain).
  enum class PointVerdict { kTaken, kNotImproving, kInfeasible, kToleranceSized };
  // Lowers this worker's limits, and publishes them, when the point is taken.
  // The caller holds async_limits_.offer_mutex_.
  PointVerdict lowerLimits(const std::vector<double>& sol, double solobj,
                           double reference);
  PointVerdict judgePoint(const std::vector<double>& sol, double reference,
                          double& transformed_solobj) const;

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

  HighsInt& getHeurNumSuccessObservations() {
    return heur_stats.numSuccessObservations;
  }

  HighsInt& getHeurNumInfeasObservations() {
    return heur_stats.numInfeasObservations;
  }

  double& getHeurSuccessObservations() {
    return heur_stats.successObservations;
  }

  double& getHeurInfeasObservations() { return heur_stats.infeasObservations; }

  void setHeurTerminationStatus(HighsModelStatus status) {
    heur_stats.termination_status_ = status;
  }

  bool terminatorTerminated() const {
    return heur_stats.termination_status_ != HighsModelStatus::kNotset;
  }

  void updateHeurStatsMaxSubMipLevel(HighsInt new_level) {
    heur_stats.max_submip_level =
        std::max(new_level, heur_stats.max_submip_level);
  }

  void getHeurStatsValues(
      int64_t& total_repair_lp, int64_t& total_repair_lp_feasible,
      int64_t& total_repair_lp_iterations, int64_t& lp_iterations,
      double& successObservations, HighsInt& numSuccessObservations,
      double& infeasObservations, HighsInt& numInfeasObservations,
      HighsInt& max_submip_level, HighsModelStatus& termination_status) const;

  void resetHeurStats();
};

#endif
