/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/RootProbe.h
 * @brief The complementarity root probe (RootProbe): the admission of a
 * root probe pass, the serial or parallel pass, and what is applied from it.
 */
#ifndef BEERS_MIP_ROOT_PROBE_H_
#define BEERS_MIP_ROOT_PROBE_H_

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "beers/mip/DeferredSolution.h"
#include "beers/mip/ProbePass.h"
#include "beers/util/log_layout.hpp"
#include "lp_data/HConst.h"
#include "lp_data/HighsLp.h"
#include "mip/HighsDomainChange.h"
#include "util/HighsInt.h"

class HighsDomain;
class HighsLpRelaxation;
class HighsMipSolver;
struct HighsMipSolverData;

namespace beers {
namespace mip {

// One complementarity root probe (HighsMipSolverData::complementarityRootProbe;
// mechanism and measurements in docs/compl_probe.md): tentatively force one
// side of each undecided pair on a private copy of the global domain, refute
// it by propagation or by a private LP copy against the cutoff, and apply the
// opposite sides, the improving-solution bound and the dual proofs the pass
// decided to the global domain.
//
// One object runs one probe: construct it with the root LP (or nullptr) and
// call run() once, which returns the number of decided sides.  run() is the
// sequence of the phases; the data members are the state the phases share.
//
// Threads.  Every phase runs on the calling (main) thread.  The parallel pass
// (runParallelPass) runs one ProbePass per worker: worker 0 on the calling
// thread, the others on side threads it spawns and joins before it returns.
// A side thread captures `w` by value and everything else by reference: its
// slice of the pairs, the decision bus, its worker record (locals of
// runParallelPass) and, through `this`, `probe_deadline`, `stall_limit` and
// the solver data (`upper_limit`), which nothing writes while the side
// threads run.  The members below are written on the calling thread only.
class RootProbe {
 public:
  RootProbe(HighsMipSolverData& mipdata, HighsLpRelaxation* rootlp);
  HighsInt run();

 private:
  // --- Phases of run(), in their order.
  // Admission and budget: false when no pass runs (the probe returns 0).
  bool admitted();
  // The pass clock, the live row, the deadline and the pass LP.
  void startPass();
  // The per-side and per-pair stores the pass harvests into.
  void prepareHarvest();
  // The private domain of the pass and its work baselines.
  void openPassDomain();
  // The scan order of the pairs and the yield-stall limit.
  void orderPairs();
  // The number of pass workers (1: the serial pass).
  void chooseWorkers();
  void runParallelPass();
  void runSerialPass();
  // Census line of the decided sides (BEERS_LP_PROBE_LOG).
  void logDecisionCensus();
  void seedPseudocosts();
  void promoteLeveragePairs();
  // Effort and time of the pass, and its trace line.
  void bookEffortAndTime();
  // Root closure: no solution below the cutoff exists.
  void markNoImprovement();
  // The decided sides on the global domain.
  void applyDecisions();
  // The improving-solution bound and the dual proofs.
  void applyByProducts();
  void reportPass();
  // The parallel pass's buffered incumbent candidates.
  void addDeferredSolutions();

  // --- The arguments of the probe and the model's pairs.
  HighsMipSolverData& mipdata;
  HighsMipSolver& mipsolver;
  HighsLpRelaxation* const rootlp;
  const std::vector<HighsLp::ComplementarityPair>& pairs;
  const std::vector<HighsLp::ComplementarityRowPair>& row_pairs;

  // --- Admission.
  bool det_budget = false;

  // --- The pass's setting.
  double probe_t0 = 0.0;
  std::unique_ptr<beers::util::LiveRow> probe_live;
  double probe_deadline = 0.0;
  bool use_lp = false;
  HighsInt num_col = 0;
  bool leverage_on = false;
  bool seed_pseudocost = false;
  // Two-sided per-pair branching value for the leverage promotion.
  std::vector<double> pair_minz;
  std::unique_ptr<HighsDomain> probedom;
  int64_t probe_prop0 = 0;
  double probe_work0 = 0.0;
  std::vector<size_t> order;
  size_t stall_limit = 0;
  std::atomic<bool> no_cancel{false};

  // --- What the pass decided and harvested.
  std::vector<HighsDomainChange> decisions;
  double improving_lb = -kHighsInf;
  std::vector<ProbeProof> proofs;
  // Incumbent candidates the parallel pass buffered (always empty on the
  // serial path, whose LPs add them at once); added at the end.
  std::vector<DeferredSolution> deferred_sols;
  int num_workers = 1;
  bool proved_no_improvement = false;
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_ROOT_PROBE_H_
