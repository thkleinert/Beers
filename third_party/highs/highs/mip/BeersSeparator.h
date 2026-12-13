/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/BeersSeparator.h
 * @brief Base class for separators
 *
 */

#ifndef MIP_BEERS_SEPARATOR_H_
#define MIP_BEERS_SEPARATOR_H_

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "util/BeersInt.h"

const std::string kImplboundSepaString = "Separation: Implied bounds";
const std::string kCliqueSepaString = "Separation: Clique";
const std::string kTableauSepaString = "Separation: Tableau";
const std::string kPathAggrSepaString = "Separation: Path aggregation";
const std::string kModKSepaString = "Separation: Mod-k";

class BeersLpRelaxation;
class BeersTransformedLp;
class BeersCutPool;
class BeersLpAggregator;
class BeersMipSolver;

/// Helper class to compute single-row relaxations from the current LP
/// relaxation by substituting bounds and aggregating rows
class BeersSeparator {
 private:
  BeersInt numCutsFound;
  BeersInt numCalls;
  int clockIndex;
  std::string name_;
  // Search depth of the node whose LP is currently being separated.  Points
  // at the owning BeersSeparation's member, which refreshes it once per
  // BeersSeparation::separate() call from BeersSearch::getCurrentDepth().
  // Null (and 0) for the root separation object, which never enters the
  // tree.  Separators are per-worker, so no cross-thread sharing.
  const BeersInt* node_depth_ptr_ = nullptr;

 public:
  void setNodeDepthPtr(const BeersInt* p) { node_depth_ptr_ = p; }
  BeersInt nodeDepth() const {
    return node_depth_ptr_ ? *node_depth_ptr_ : BeersInt{0};
  }

  BeersSeparator(const BeersMipSolver& mipsolver, const std::string& name);

  virtual void separateLpSolution(BeersLpRelaxation& lpRelaxation,
                                  BeersLpAggregator& lpAggregator,
                                  BeersTransformedLp& transLp,
                                  BeersCutPool& cutpool) = 0;

  void run(BeersLpRelaxation& lpRelaxation, BeersLpAggregator& lpAggregator,
           BeersTransformedLp& transLp, BeersCutPool& cutpool);

  BeersInt getNumCutsFound() const { return numCutsFound; }

  BeersInt getNumCalls() const { return numCalls; }

  const std::string& getName() const { return name_; }

  // Optional split of this separator's output into named sub-families.
  // getNumCutsFound() is a pool/local-row DELTA and so cannot tell apart
  // families that share one separator object -- the complementarity
  // separator emits BOTH Balas intersection cuts and bound-product cuts,
  // with different validity scope, different delivery and different
  // controls.  Separators that mix families override this to report the
  // per-family counts; they are printed as sub-lines under the family
  // total in the solving report and are NOT added into it.
  virtual std::vector<std::pair<std::string, int64_t>> cutBreakdown() const {
    return {};
  }

  // Zero the counters once they have been flushed into the aggregate
  // per-name totals (BeersMipSolverData::sepa_cut_totals_).
  virtual void resetStats() {
    numCutsFound = 0;
    numCalls = 0;
  }

  virtual ~BeersSeparator() {}
};

#endif
