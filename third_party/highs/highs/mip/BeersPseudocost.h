/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef BEERS_PSEUDOCOST_H_
#define BEERS_PSEUDOCOST_H_

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <vector>

#include "util/BeersInt.h"

class BeersMipSolver;
namespace presolve {
class BeersPostsolveStack;
}

class BeersPseudocost;

constexpr double minThreshold = 1e-6;

struct BeersPseudocostInitialization {
  std::vector<double> pseudocostup;
  std::vector<double> pseudocostdown;
  std::vector<BeersInt> nsamplesup;
  std::vector<BeersInt> nsamplesdown;
  std::vector<double> inferencesup;
  std::vector<double> inferencesdown;
  std::vector<BeersInt> ninferencesup;
  std::vector<BeersInt> ninferencesdown;
  std::vector<double> conflictscoreup;
  std::vector<double> conflictscoredown;
  double cost_total;
  double inferences_total;
  double conflict_avg_score;
  int64_t nsamplestotal;
  int64_t ninferencestotal;

  BeersPseudocostInitialization(const BeersPseudocost& pscost,
                                BeersInt maxCount);
  BeersPseudocostInitialization(
      const BeersPseudocost& pscost, BeersInt maxCount,
      const presolve::BeersPostsolveStack& postsolveStack);
};

struct BeersPseudocostDelta {
  BeersInt col = -1;
  BeersInt nsamplesup = 0;
  BeersInt nsamplesdown = 0;
  BeersInt ninferencesup = 0;
  BeersInt ninferencesdown = 0;
  BeersInt ncutoffsup = 0;
  BeersInt ncutoffsdown = 0;
  double pseudocostup_sum = 0.0;
  double pseudocostdown_sum = 0.0;
  double inferencesup_sum = 0.0;
  double inferencesdown_sum = 0.0;
  double conflictscoreup_sum = 0.0;
  double conflictscoredown_sum = 0.0;
};

class BeersPseudocost {
  friend struct BeersPseudocostInitialization;
  std::vector<double> pseudocostup;
  std::vector<double> pseudocostdown;
  std::vector<BeersInt> nsamplesup;
  std::vector<BeersInt> nsamplesdown;
  std::vector<double> inferencesup;
  std::vector<double> inferencesdown;
  std::vector<BeersInt> ninferencesup;
  std::vector<BeersInt> ninferencesdown;
  std::vector<BeersInt> ncutoffsup;
  std::vector<BeersInt> ncutoffsdown;
  std::vector<double> conflictscoreup;
  std::vector<double> conflictscoredown;
  std::vector<BeersInt> changedpos;
  std::vector<BeersPseudocostDelta> deltas;

  double conflict_weight;
  double conflict_avg_score;
  double cost_total;
  double inferences_total;
  double delta_cost_sum;
  double delta_inferences_sum;
  int64_t nsamplestotal;
  int64_t ninferencestotal;
  int64_t ncutoffstotal;
  int64_t delta_nsamplestotal;
  int64_t delta_ninferencestotal;
  BeersInt minreliable;
  double degeneracyFactor;

  BeersPseudocostDelta& markChanged(BeersInt col) {
    assert(col >= 0 && col < static_cast<BeersInt>(changedpos.size()));
    if (changedpos[col] == -1) {
      changedpos[col] = static_cast<BeersInt>(deltas.size());
      deltas.emplace_back();
      deltas.back().col = col;
    }
    return deltas[changedpos[col]];
  }

  template <typename CountType>
  static void addDeltaAverage(double& avg, CountType& count, double delta_sum,
                              CountType delta_count) {
    if (delta_count <= 0) return;
    avg = (avg * static_cast<double>(count) + delta_sum) /
          static_cast<double>(count + delta_count);
    count += delta_count;
  }

 public:
  BeersPseudocost() = default;
  BeersPseudocost(const BeersMipSolver& mipsolver);

  void increaseConflictWeight() {
    conflict_weight *= 1.02;

    if (conflict_weight > 1000.0) {
      double scale = 1.0 / conflict_weight;
      conflict_weight = 1.0;
      conflict_avg_score *= scale;

      for (size_t i = 0; i != conflictscoreup.size(); ++i) {
        conflictscoreup[i] *= scale;
        conflictscoredown[i] *= scale;
      }
      for (BeersPseudocostDelta& delta : deltas) {
        delta.conflictscoreup_sum *= scale;
        delta.conflictscoredown_sum *= scale;
      }
    }
  }

  void setDegeneracyFactor(double degeneracyFactor) {
    assert(degeneracyFactor >= 1.0);
    this->degeneracyFactor = degeneracyFactor;
  }

  void increaseConflictScoreUp(BeersInt col) {
    BeersPseudocostDelta& delta = markChanged(col);
    conflictscoreup[col] += conflict_weight;
    conflict_avg_score += conflict_weight;
    delta.conflictscoreup_sum += conflict_weight;
  }

  void increaseConflictScoreDown(BeersInt col) {
    BeersPseudocostDelta& delta = markChanged(col);
    conflictscoredown[col] += conflict_weight;
    conflict_avg_score += conflict_weight;
    delta.conflictscoredown_sum += conflict_weight;
  }

  void setMinReliable(BeersInt minreliable) { this->minreliable = minreliable; }

  BeersInt getMinReliable() const { return minreliable; }

  void addCutoffObservation(BeersInt col, bool upbranch) {
    BeersPseudocostDelta& delta = markChanged(col);
    ++ncutoffstotal;
    if (upbranch) {
      ncutoffsup[col] += 1;
      delta.ncutoffsup += 1;
    } else {
      ncutoffsdown[col] += 1;
      delta.ncutoffsdown += 1;
    }
  }

  void addObservation(BeersInt col, double delta, double objdelta) {
    assert(delta != 0.0);
    assert(objdelta >= 0.0);
    BeersPseudocostDelta& ps_delta = markChanged(col);
    if (delta > 0.0) {
      double unit_gain = objdelta / delta;
      double d = unit_gain - pseudocostup[col];
      nsamplesup[col] += 1;
      pseudocostup[col] += d / nsamplesup[col];
      ps_delta.nsamplesup += 1;
      ps_delta.pseudocostup_sum += unit_gain;

      d = unit_gain - cost_total;
      ++nsamplestotal;
      cost_total += d / static_cast<double>(nsamplestotal);
      ++delta_nsamplestotal;
      delta_cost_sum += unit_gain;
    } else {
      double unit_gain = -objdelta / delta;
      double d = unit_gain - pseudocostdown[col];
      nsamplesdown[col] += 1;
      pseudocostdown[col] += d / nsamplesdown[col];
      ps_delta.nsamplesdown += 1;
      ps_delta.pseudocostdown_sum += unit_gain;

      d = unit_gain - cost_total;
      ++nsamplestotal;
      cost_total += d / static_cast<double>(nsamplestotal);
      ++delta_nsamplestotal;
      delta_cost_sum += unit_gain;
    }
  }

  void addInferenceObservation(BeersInt col, BeersInt ninferences,
                               bool upbranch) {
    BeersPseudocostDelta& delta = markChanged(col);
    double d = ninferences - inferences_total;
    ++ninferencestotal;
    inferences_total += d / static_cast<double>(ninferencestotal);
    ++delta_ninferencestotal;
    delta_inferences_sum += ninferences;
    if (upbranch) {
      d = ninferences - inferencesup[col];
      ninferencesup[col] += 1;
      inferencesup[col] += d / ninferencesup[col];
      delta.ninferencesup += 1;
      delta.inferencesup_sum += ninferences;
    } else {
      d = ninferences - inferencesdown[col];
      ninferencesdown[col] += 1;
      inferencesdown[col] += d / ninferencesdown[col];
      delta.ninferencesdown += 1;
      delta.inferencesdown_sum += ninferences;
    }
  }

  bool isReliable(BeersInt col) const {
    return std::min(nsamplesup[col], nsamplesdown[col]) >= minreliable;
  }

  double getAvgPseudocost() const { return cost_total; }

  double getPseudocostUp(BeersInt col, double frac, double offset) const {
    double up = std::ceil(frac) - frac;
    double cost;

    if (nsamplesup[col] == 0 || nsamplesup[col] < minreliable) {
      double weightPs =
          nsamplesup[col] == 0
              ? 0
              : 0.9 + 0.1 * nsamplesup[col] / static_cast<double>(minreliable);
      cost = weightPs * pseudocostup[col];
      cost += (1.0 - weightPs) * getAvgPseudocost();
    } else
      cost = pseudocostup[col];
    return up * (offset + cost);
  }

  double getPseudocostDown(BeersInt col, double frac, double offset) const {
    double down = frac - std::floor(frac);
    double cost;

    if (nsamplesdown[col] == 0 || nsamplesdown[col] < minreliable) {
      double weightPs = nsamplesdown[col] == 0
                            ? 0
                            : 0.9 + 0.1 * nsamplesdown[col] /
                                        static_cast<double>(minreliable);
      cost = weightPs * pseudocostdown[col];
      cost += (1.0 - weightPs) * getAvgPseudocost();
    } else
      cost = pseudocostdown[col];

    return down * (offset + cost);
  }

  double getPseudocostUp(BeersInt col, double frac) const {
    double up = std::ceil(frac) - frac;
    if (nsamplesup[col] == 0) return up * cost_total;
    return up * pseudocostup[col];
  }

  double getPseudocostDown(BeersInt col, double frac) const {
    double down = frac - std::floor(frac);
    if (nsamplesdown[col] == 0) return down * cost_total;
    return down * pseudocostdown[col];
  }

  // Returns estimated objective improvement for pushing col down by delta
  // (e.g. from its current LP value to 0). Used for complementarity branching
  // where the push distance is not necessarily a fractional part in [0,1].
  double getPseudocostDownByDelta(BeersInt col, double delta) const {
    if (nsamplesdown[col] == 0 || nsamplesdown[col] < minreliable) {
      double w = nsamplesdown[col] == 0
                     ? 0.0
                     : 0.9 + 0.1 * nsamplesdown[col] /
                                 static_cast<double>(minreliable);
      return delta * (w * pseudocostdown[col] + (1.0 - w) * cost_total);
    }
    return delta * pseudocostdown[col];
  }

  // Up-direction twin of getPseudocostDownByDelta: estimated objective
  // improvement for pushing col UP by delta.  Used for complementarity
  // branching on an upper-side pair, whose primal-tight child moves the
  // column up onto its reference bound.
  double getPseudocostUpByDelta(BeersInt col, double delta) const {
    if (nsamplesup[col] == 0 || nsamplesup[col] < minreliable) {
      double w = nsamplesup[col] == 0
                     ? 0.0
                     : 0.9 + 0.1 * nsamplesup[col] /
                                 static_cast<double>(minreliable);
      return delta * (w * pseudocostup[col] + (1.0 - w) * cost_total);
    }
    return delta * pseudocostup[col];
  }

  double getScore(BeersInt col, double upcost, double downcost) const {
    double costScore = std::max(upcost, minThreshold) *
                       std::max(downcost, minThreshold) /
                       std::max(minThreshold, cost_total * cost_total);
    double inferenceScore =
        std::max(inferencesup[col], minThreshold) *
        std::max(inferencesdown[col], minThreshold) /
        std::max(minThreshold, inferences_total * inferences_total);

    double cutOffScoreUp =
        ncutoffsup[col] /
        std::max(1.0, static_cast<double>(ncutoffsup[col]) +
                          static_cast<double>(nsamplesup[col]));
    double cutOffScoreDown =
        ncutoffsdown[col] /
        std::max(1.0, static_cast<double>(ncutoffsdown[col]) +
                          static_cast<double>(nsamplesdown[col]));
    double avgCutoffs = static_cast<double>(ncutoffstotal) /
                        std::max(1.0, static_cast<double>(ncutoffstotal) +
                                          static_cast<double>(nsamplestotal));

    double cutoffScore = std::max(cutOffScoreUp, minThreshold) *
                         std::max(cutOffScoreDown, minThreshold) /
                         std::max(minThreshold, avgCutoffs * avgCutoffs);

    double conflictScoreUp = conflictscoreup[col] / conflict_weight;
    double conflictScoreDown = conflictscoredown[col] / conflict_weight;
    double conflictScoreAvg =
        conflict_avg_score /
        (conflict_weight * static_cast<double>(conflictscoreup.size()));
    double conflictScore =
        std::max(conflictScoreUp, minThreshold) *
        std::max(conflictScoreDown, minThreshold) /
        std::max(minThreshold, conflictScoreAvg * conflictScoreAvg);

    auto mapScore = [](double score) { return 1.0 - 1.0 / (1.0 + score); };
    return mapScore(costScore) / degeneracyFactor +
           degeneracyFactor *
               (1e-2 * mapScore(conflictScore) +
                1e-4 * (mapScore(cutoffScore) + mapScore(inferenceScore)));
  }

  double getScore(BeersInt col, double frac) const {
    double upcost = getPseudocostUp(col, frac);
    double downcost = getPseudocostDown(col, frac);

    return getScore(col, upcost, downcost);
  }

  double getScoreUp(BeersInt col, double frac) const {
    double costScore =
        getPseudocostUp(col, frac) / std::max(minThreshold, cost_total);
    double inferenceScore =
        inferencesup[col] / std::max(minThreshold, inferences_total);

    double cutOffScoreUp =
        ncutoffsup[col] /
        std::max(1.0, static_cast<double>(ncutoffsup[col]) +
                          static_cast<double>(nsamplesup[col]));
    double avgCutoffs = static_cast<double>(ncutoffstotal) /
                        std::max(1.0, static_cast<double>(ncutoffstotal) +
                                          static_cast<double>(nsamplestotal));

    double cutoffScore = cutOffScoreUp / std::max(minThreshold, avgCutoffs);

    double conflictScoreUp = conflictscoreup[col] / conflict_weight;
    double conflictScoreAvg =
        conflict_avg_score /
        (conflict_weight * static_cast<double>(conflictscoreup.size()));
    double conflictScore =
        conflictScoreUp / std::max(minThreshold, conflictScoreAvg);

    auto mapScore = [](double score) { return 1.0 - 1.0 / (1.0 + score); };

    return mapScore(costScore) +
           (1e-2 * mapScore(conflictScore) +
            1e-4 * (mapScore(cutoffScore) + mapScore(inferenceScore)));
  }

  double getScoreDown(BeersInt col, double frac) const {
    double costScore =
        getPseudocostDown(col, frac) / std::max(minThreshold, cost_total);
    double inferenceScore =
        inferencesdown[col] / std::max(minThreshold, inferences_total);

    double cutOffScoreDown =
        ncutoffsdown[col] /
        std::max(1.0, static_cast<double>(ncutoffsdown[col]) +
                          static_cast<double>(nsamplesdown[col]));
    double avgCutoffs = static_cast<double>(ncutoffstotal) /
                        std::max(1.0, static_cast<double>(ncutoffstotal) +
                                          static_cast<double>(nsamplestotal));

    double cutoffScore = cutOffScoreDown / std::max(minThreshold, avgCutoffs);

    double conflictScoreDown = conflictscoredown[col] / conflict_weight;
    double conflictScoreAvg =
        conflict_avg_score /
        (conflict_weight * static_cast<double>(conflictscoredown.size()));
    double conflictScore =
        conflictScoreDown / std::max(minThreshold, conflictScoreAvg);

    auto mapScore = [](double score) { return 1.0 - 1.0 / (1.0 + score); };

    return mapScore(costScore) +
           (1e-2 * mapScore(conflictScore) +
            1e-4 * (mapScore(cutoffScore) + mapScore(inferenceScore)));
  }

  double getAvgInferencesUp(BeersInt col) const { return inferencesup[col]; }

  double getAvgInferencesDown(BeersInt col) const {
    return inferencesdown[col];
  }

  void flushPseudoCost(BeersPseudocost& pseudocost) {
    assert(pseudocost.ncutoffsup.size() == this->ncutoffsup.size());
    for (const BeersPseudocostDelta& delta : pseudocost.deltas) {
      const BeersInt col = delta.col;
      assert(col >= 0 &&
             col < static_cast<BeersInt>(pseudocost.ncutoffsup.size()));
      addDeltaAverage(this->pseudocostup[col], this->nsamplesup[col],
                      delta.pseudocostup_sum, delta.nsamplesup);
      addDeltaAverage(this->pseudocostdown[col], this->nsamplesdown[col],
                      delta.pseudocostdown_sum, delta.nsamplesdown);
      addDeltaAverage(this->inferencesup[col], this->ninferencesup[col],
                      delta.inferencesup_sum, delta.ninferencesup);
      addDeltaAverage(this->inferencesdown[col], this->ninferencesdown[col],
                      delta.inferencesdown_sum, delta.ninferencesdown);
      const double conflict_scale =
          this->conflict_weight / pseudocost.conflict_weight;
      const double conflict_delta_up =
          conflict_scale * delta.conflictscoreup_sum;
      const double conflict_delta_down =
          conflict_scale * delta.conflictscoredown_sum;
      this->conflictscoreup[col] += conflict_delta_up;
      this->conflictscoredown[col] += conflict_delta_down;
      this->conflict_avg_score += conflict_delta_up + conflict_delta_down;
      this->ncutoffsup[col] += delta.ncutoffsup;
      this->ncutoffsdown[col] += delta.ncutoffsdown;
      this->ncutoffstotal += delta.ncutoffsup + delta.ncutoffsdown;
    }
    addDeltaAverage(this->cost_total, this->nsamplestotal,
                    pseudocost.delta_cost_sum, pseudocost.delta_nsamplestotal);
    addDeltaAverage(this->inferences_total, this->ninferencestotal,
                    pseudocost.delta_inferences_sum,
                    pseudocost.delta_ninferencestotal);
    pseudocost.removeChanged();
  }

  void syncPseudoCost(BeersPseudocost& pseudocost) {
    std::copy(pseudocostup.begin(), pseudocostup.end(),
              pseudocost.pseudocostup.begin());
    std::copy(pseudocostdown.begin(), pseudocostdown.end(),
              pseudocost.pseudocostdown.begin());
    std::copy(nsamplesup.begin(), nsamplesup.end(),
              pseudocost.nsamplesup.begin());
    std::copy(nsamplesdown.begin(), nsamplesdown.end(),
              pseudocost.nsamplesdown.begin());
    std::copy(inferencesup.begin(), inferencesup.end(),
              pseudocost.inferencesup.begin());
    std::copy(inferencesdown.begin(), inferencesdown.end(),
              pseudocost.inferencesdown.begin());
    std::copy(ninferencesup.begin(), ninferencesup.end(),
              pseudocost.ninferencesup.begin());
    std::copy(ninferencesdown.begin(), ninferencesdown.end(),
              pseudocost.ninferencesdown.begin());
    std::copy(ncutoffsup.begin(), ncutoffsup.end(),
              pseudocost.ncutoffsup.begin());
    std::copy(ncutoffsdown.begin(), ncutoffsdown.end(),
              pseudocost.ncutoffsdown.begin());
    std::copy(conflictscoreup.begin(), conflictscoreup.end(),
              pseudocost.conflictscoreup.begin());
    std::copy(conflictscoredown.begin(), conflictscoredown.end(),
              pseudocost.conflictscoredown.begin());
    pseudocost.conflict_weight = conflict_weight;
    pseudocost.conflict_avg_score = conflict_avg_score;
    pseudocost.cost_total = cost_total;
    pseudocost.inferences_total = inferences_total;
    pseudocost.nsamplestotal = nsamplestotal;
    pseudocost.ninferencestotal = ninferencestotal;
    pseudocost.ncutoffstotal = ncutoffstotal;
    pseudocost.removeChanged();
  }

  void removeChanged() {
    for (const BeersPseudocostDelta& delta : deltas) {
      changedpos[delta.col] = -1;
    }
    deltas.clear();
    delta_cost_sum = 0.0;
    delta_inferences_sum = 0.0;
    delta_nsamplestotal = 0;
    delta_ninferencestotal = 0;
  }
};

#endif
