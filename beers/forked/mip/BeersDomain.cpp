/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/BeersDomain.cpp; modified for Beers.
#include "mip/BeersDomain.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <queue>

#include "../extern/pdqsort/pdqsort.h"
#include "mip/BeersConflictPool.h"
#include "mip/BeersCutPool.h"
#include "mip/BeersCutSafety.h"
#include "mip/BeersMipSolverData.h"
#include "beers/data/env_flag.hpp"

#if defined(__GNUC__) || defined(__clang__)
#define BEERS_DOMAIN_FORCE_INLINE inline __attribute__((always_inline))
#else
#define BEERS_DOMAIN_FORCE_INLINE inline
#endif

#ifndef NDEBUG
// The incremental activity update and computeMin/MaxActivity sum the same row
// in different orders, so they agree only to ROUNDING -- not to an absolute
// tolerance.  Comparing them against feastol works while activities are
// O(1..1e6), but the bilevel KKT models append dense SD aggregate rows whose
// activities reach ~1e10, and there one ulp of the BeersCDouble compensation
// word already exceeds feastol: the assert then fires on a difference whose
// RELATIVE size is ~1e-16 (measured on general20-20-20-20-20-2: hi words
// identical, lo words 5.8e-06 vs 2.1e-06 against an activity of 4.3e10).
// Scale the tolerance by the activity magnitude, as the rest of the MIP code
// does for activity comparisons.
static bool debugActivitiesAgree(const BeersCDouble& incremental,
                                 const BeersCDouble& recomputed,
                                 double feastol) {
  const double diff = std::fabs(double(incremental - recomputed));
  return diff <= feastol * std::max(1.0, std::fabs(double(recomputed)));
}
#endif

// The product of a coefficient and a bound is formed in double-double
// precision, like the bound-change deltas of computeDelta. A product rounded
// to double loses up to half an ulp of its magnitude, which on huge bounds is
// far above the feasibility tolerance: a recomputed activity then disagrees
// with the incrementally updated one, and the error survives once the bound
// is tightened, so propagation can declare a feasible node infeasible.
static BeersCDouble activityContributionMin(double coef, const double& lb,
                                            const double& ub) {
  if (coef < 0) {
    if (ub == kBeersInf) return -kBeersInf;

    return coef * static_cast<BeersCDouble>(ub);
  } else {
    if (lb == -kBeersInf) return -kBeersInf;

    return coef * static_cast<BeersCDouble>(lb);
  }
}

static BeersCDouble activityContributionMax(double coef, const double& lb,
                                            const double& ub) {
  if (coef < 0) {
    if (lb == -kBeersInf) return kBeersInf;

    return coef * static_cast<BeersCDouble>(lb);
  } else {
    if (ub == kBeersInf) return kBeersInf;

    return coef * static_cast<BeersCDouble>(ub);
  }
}

static BeersCDouble computeDelta(double val, double oldbound, double newbound,
                                 double inf, BeersInt& numinfs) {
  if (oldbound == inf) {
    --numinfs;
    return static_cast<BeersCDouble>(newbound) * val;
  } else if (newbound == inf) {
    ++numinfs;
    return static_cast<BeersCDouble>(-oldbound) * val;
  } else {
    return (static_cast<BeersCDouble>(newbound) -
            static_cast<BeersCDouble>(oldbound)) *
           val;
  }
}

// computeDelta for one column's bound move, with the parts that do not depend
// on the matrix entry evaluated once: the case split on the infinite bounds
// and the BeersCDouble bound difference.  Per entry it does what
// computeDelta's branch does -- the same counter step and the same product
// base * val -- so every delta is bitwise computeDelta's.
namespace {
struct BoundMoveDelta {
  int step;  // change of the row's infinite-contribution counter
  BeersCDouble base;
  BoundMoveDelta(double oldbound, double newbound, double inf) {
    if (oldbound == inf) {
      step = -1;
      base = static_cast<BeersCDouble>(newbound);
    } else if (newbound == inf) {
      step = 1;
      base = static_cast<BeersCDouble>(-oldbound);
    } else {
      step = 0;
      base = static_cast<BeersCDouble>(newbound) -
             static_cast<BeersCDouble>(oldbound);
    }
  }
  BeersCDouble operator()(double val, BeersInt& numinfs) const {
    numinfs += step;
    return base * val;
  }
};
}  // namespace

// The range of a column for the capacity thresholds of propagation.
double BeersDomain::boundRange(double upper_bound, double lower_bound,
                               double tolerance, BeersVarType var_type) const {
  // The range is infinite if one of the bounds is infinite.
  if (lower_bound <= -kBeersInf || upper_bound >= kBeersInf) return kBeersInf;
  double range = upper_bound - lower_bound;
  return range - (var_type == BeersVarType::kContinuous
                      ? std::max(0.3 * range, 1000.0 * tolerance)
                      : tolerance);
}

BeersDomain::BeersDomain(BeersMipSolver& mipsolver) : mipsolver(&mipsolver) {
  col_lower_ = mipsolver.model_->col_lower_;
  col_upper_ = mipsolver.model_->col_upper_;
  colLowerPos_.assign(mipsolver.numCol(), -1);
  colUpperPos_.assign(mipsolver.numCol(), -1);
  changedcolsflags_.resize(mipsolver.numCol());
  changedcols_.reserve(mipsolver.numCol());
  // Node-local row bounds start as the model's row bounds; tightened only by
  // row-active complementarity branching.
  row_lower_ = mipsolver.model_->row_lower_;
  row_upper_ = mipsolver.model_->row_upper_;
  rowLowerPos_.assign(mipsolver.numRow(), -1);
  rowUpperPos_.assign(mipsolver.numRow(), -1);
  changedrowsflags_.resize(mipsolver.numRow());
  changedrows_.reserve(mipsolver.numRow());
  infeasible_reason = Reason::unspecified();
  infeasible_ = false;
}

void BeersDomain::addCutpool(BeersCutPool& cutpool) {
  BeersInt cutpoolindex = cutpoolpropagation.size();
  cutpoolpropagation.emplace_back(cutpoolindex, this, cutpool);
}

void BeersDomain::addConflictPool(BeersConflictPool& conflictPool) {
  BeersInt conflictPoolIndex = conflictPoolPropagation.size();
  conflictPoolPropagation.emplace_back(conflictPoolIndex, this, conflictPool);
}

void BeersDomain::ConflictPoolPropagation::linkWatchedLiteral(
    BeersInt linkPos) {
  assert(watchedLiterals_[linkPos].domchg.column != -1);
  BeersInt& head =
      watchedLiterals_[linkPos].domchg.boundtype == BeersBoundType::kLower
          ? colLowerWatched_[watchedLiterals_[linkPos].domchg.column]
          : colUpperWatched_[watchedLiterals_[linkPos].domchg.column];

  watchedLiterals_[linkPos].prev = -1;
  watchedLiterals_[linkPos].next = head;
  if (head != -1) watchedLiterals_[head].prev = linkPos;
  head = linkPos;
}

void BeersDomain::ConflictPoolPropagation::unlinkWatchedLiteral(
    BeersInt linkPos) {
  if (watchedLiterals_[linkPos].domchg.column == -1) return;

  BeersInt& head =
      watchedLiterals_[linkPos].domchg.boundtype == BeersBoundType::kLower
          ? colLowerWatched_[watchedLiterals_[linkPos].domchg.column]
          : colUpperWatched_[watchedLiterals_[linkPos].domchg.column];
  watchedLiterals_[linkPos].domchg.column = -1;
  BeersInt prev = watchedLiterals_[linkPos].prev;
  BeersInt next = watchedLiterals_[linkPos].next;
  if (prev != -1)
    watchedLiterals_[prev].next = next;
  else
    head = next;

  if (next != -1) watchedLiterals_[next].prev = prev;
}

BeersDomain::ConflictPoolPropagation::ConflictPoolPropagation(
    BeersInt conflictpoolindex, BeersDomain* domain,
    BeersConflictPool& conflictpool_)
    : conflictpoolindex(conflictpoolindex),
      domain(domain),
      conflictpool_(&conflictpool_) {
  colLowerWatched_.resize(domain->mipsolver->numCol(), -1);
  colUpperWatched_.resize(domain->mipsolver->numCol(), -1);
  conflictpool_.addPropagationDomain(this);
  // The pool can already hold conflicts when the domain registers, for
  // example when the global domain is rebuilt after a restart.  Watch them as
  // if they had been added after the registration.
  const std::vector<std::pair<BeersInt, BeersInt>>& ranges =
      conflictpool_.getConflictRanges();
  for (BeersInt conflict = 0; conflict != BeersInt(ranges.size()); ++conflict)
    if (ranges[conflict].first != -1) conflictAdded(conflict);
}

BeersDomain::ConflictPoolPropagation::ConflictPoolPropagation(
    const ConflictPoolPropagation& other)
    : conflictpoolindex(other.conflictpoolindex),
      domain(other.domain),
      conflictpool_(other.conflictpool_),
      colLowerWatched_(other.colLowerWatched_),
      colUpperWatched_(other.colUpperWatched_),
      conflictFlag_(other.conflictFlag_),
      propagateConflictInds_(other.propagateConflictInds_),
      watchedLiterals_(other.watchedLiterals_) {
  if (!domain->mipsolver->mipdata_->parallelLockActive() ||
      conflictpool_ != &domain->mipsolver->mipdata_->getConflictPool())
    conflictpool_->addPropagationDomain(this);
}

BeersDomain::ConflictPoolPropagation&
BeersDomain::ConflictPoolPropagation::operator=(
    const ConflictPoolPropagation& other) {
  if (this == &other) return *this;
  if (conflictpool_) conflictpool_->removePropagationDomain(this);
  conflictpoolindex = other.conflictpoolindex;
  domain = other.domain;
  conflictpool_ = other.conflictpool_;
  colLowerWatched_ = other.colLowerWatched_;
  colUpperWatched_ = other.colUpperWatched_;
  conflictFlag_ = other.conflictFlag_;
  propagateConflictInds_ = other.propagateConflictInds_;
  watchedLiterals_ = other.watchedLiterals_;
  assert(!domain->mipsolver->mipdata_->parallelLockActive());
  if (conflictpool_) conflictpool_->addPropagationDomain(this);
  return *this;
}

BeersDomain::ConflictPoolPropagation::~ConflictPoolPropagation() {
  conflictpool_->removePropagationDomain(this);
}

void BeersDomain::ConflictPoolPropagation::conflictDeleted(BeersInt conflict) {
  assert(conflict < static_cast<BeersInt>(conflictFlag_.size()));
  conflictFlag_[conflict] |= 8;
  unlinkWatchedLiteral(2 * conflict);
  unlinkWatchedLiteral(2 * conflict + 1);
}

void BeersDomain::ConflictPoolPropagation::conflictAdded(BeersInt conflict) {
  BeersInt start = conflictpool_->getConflictRanges()[conflict].first;
  BeersInt end = conflictpool_->getConflictRanges()[conflict].second;
  const std::vector<BeersDomainChange>& conflictEntries =
      conflictpool_->getConflictEntryVector();

  if (BeersInt(conflictFlag_.size()) <= conflict) {
    watchedLiterals_.resize(2 * conflict + 2);
    conflictFlag_.resize(conflict + 1);
  }

  BeersInt numWatched = 0;
  for (BeersInt i = start; i != end; ++i) {
    if (domain->isActive(conflictEntries[i])) continue;
    BeersInt watchPos = 2 * conflict + numWatched;
    watchedLiterals_[watchPos].domchg = conflictEntries[i];
    linkWatchedLiteral(watchPos);
    if (++numWatched == 2) break;
  }
  switch (numWatched) {
    case 0: {
      std::array<std::pair<BeersInt, BeersInt>, 2> latestActive;
      BeersInt numActive = 0;
      for (BeersInt i = start; i != end; ++i) {
        BeersInt pos = conflictEntries[i].boundtype == BeersBoundType::kLower
                           ? domain->colLowerPos_[conflictEntries[i].column]
                           : domain->colUpperPos_[conflictEntries[i].column];
        switch (numActive) {
          case 0:
            latestActive[0] = std::make_pair(pos, i);
            numActive = 1;
            break;
          case 1:
            latestActive[1] = std::make_pair(pos, i);
            numActive = 2;
            if (latestActive[0].first < latestActive[1].first)
              std::swap(latestActive[0], latestActive[1]);
            break;
          case 2:
            if (pos > latestActive[1].first) {
              latestActive[1] = std::make_pair(pos, i);
              if (latestActive[0].first < latestActive[1].first)
                std::swap(latestActive[0], latestActive[1]);
            }
        }
      }
      for (BeersInt i = 0; i < numActive; ++i) {
        BeersInt watchPos = 2 * conflict + i;
        watchedLiterals_[watchPos].domchg =
            conflictEntries[latestActive[i].second];
        linkWatchedLiteral(watchPos);
      }
      break;
    }
    case 1: {
      BeersInt latestActive = -1;
      BeersInt latestPos = -1;

      for (BeersInt i = start; i != end; ++i) {
        // the inactive literal is already watched, so only consider the active
        // ones
        if (!domain->isActive(conflictEntries[i])) continue;
        BeersInt pos = conflictEntries[i].boundtype == BeersBoundType::kLower
                           ? domain->colLowerPos_[conflictEntries[i].column]
                           : domain->colUpperPos_[conflictEntries[i].column];
        if (pos > latestPos) {
          latestActive = i;
          latestPos = pos;
        }
      }
      if (latestActive != -1) {
        BeersInt watchPos = 2 * conflict + 1;
        watchedLiterals_[watchPos].domchg = conflictEntries[latestActive];
        linkWatchedLiteral(watchPos);
      }
      break;
    }
    case 2:
      break;
  }

  conflictFlag_[conflict] = numWatched | (conflictFlag_[conflict] & 4);
  markPropagateConflict(conflict);
}

void BeersDomain::ConflictPoolPropagation::markPropagateConflict(
    BeersInt conflict) {
  if (conflictFlag_[conflict] < 2) {
    propagateConflictInds_.push_back(conflict);
    conflictFlag_[conflict] |= 4;
  }
}

void BeersDomain::ConflictPoolPropagation::updateActivityLbChange(
    BeersInt col, double oldbound, double newbound) {
  assert(!domain->infeasible_);

  for (BeersInt i = colLowerWatched_[col]; i != -1;
       i = watchedLiterals_[i].next) {
    BeersInt conflict = i >> 1;

    const BeersDomainChange& domchg = watchedLiterals_[i].domchg;
    uint8_t numInactiveDelta =
        (domchg.boundval > newbound) - (domchg.boundval > oldbound);
    if (numInactiveDelta != 0) {
      conflictFlag_[conflict] += numInactiveDelta;
      markPropagateConflict(conflict);
    }
  }
}

void BeersDomain::ConflictPoolPropagation::updateActivityUbChange(
    BeersInt col, double oldbound, double newbound) {
  assert(!domain->infeasible_);

  for (BeersInt i = colUpperWatched_[col]; i != -1;
       i = watchedLiterals_[i].next) {
    BeersInt conflict = i >> 1;

    const BeersDomainChange& domchg = watchedLiterals_[i].domchg;
    uint8_t numInactiveDelta =
        (domchg.boundval < newbound) - (domchg.boundval < oldbound);
    if (numInactiveDelta != 0) {
      conflictFlag_[conflict] += numInactiveDelta;
      markPropagateConflict(conflict);
    }
  }
}

void BeersDomain::ConflictPoolPropagation::propagateConflict(
    BeersInt conflict) {
  // remove propagate flag, but keep watched and deleted information
  conflictFlag_[conflict] &= (3 | 8);
  // if two inactive literals are watched or conflict has been deleted skip
  if (conflictFlag_[conflict] >= 2) return;

  if (domain->infeasible_) return;

  const std::vector<BeersDomainChange>& entries =
      conflictpool_->getConflictEntryVector();
  BeersInt start = conflictpool_->getConflictRanges()[conflict].first;
  if (start == -1) {
    unlinkWatchedLiteral(2 * conflict);
    unlinkWatchedLiteral(2 * conflict + 1);
    return;
  }
  BeersInt end = conflictpool_->getConflictRanges()[conflict].second;

  WatchedLiteral* watched = watchedLiterals_.data() + 2 * conflict;

  std::array<BeersInt, 2> inactive;
  uint8_t numInactive = 0;
  for (BeersInt i = start; i != end; ++i) {
    if (domain->isActive(entries[i])) continue;

    inactive[numInactive++] = i;
    if (numInactive == 2) break;
  }

  conflictFlag_[conflict] = numInactive;

  switch (numInactive) {
    case 0:
      assert(!domain->infeasible_);
      domain->mipsolver->mipdata_->debugSolution.nodePruned(*domain);
      domain->infeasible_ = true;
      domain->infeasible_reason = Reason::cut(
          domain->cutpoolpropagation.size() + conflictpoolindex, conflict);
      domain->infeasible_pos = domain->domchgstack_.size();
      conflictpool_->resetAge(conflict);
      // printf("conflict propagation found infeasibility\n");
      break;
    case 1: {
      BeersDomainChange domchg = domain->flip(entries[inactive[0]]);
      if (!domain->isActive(domchg)) {
        domain->changeBound(
            domain->flip(entries[inactive[0]]),
            Reason::cut(domain->cutpoolpropagation.size() + conflictpoolindex,
                        conflict));
        conflictpool_->resetAge(conflict);
      }
      // printf("conflict propagation found bound change\n");
      break;
    }
    case 2: {
      if (watched[0].domchg != entries[inactive[0]]) {
        unlinkWatchedLiteral(2 * conflict);
        watched[0].domchg = entries[inactive[0]];
        linkWatchedLiteral(2 * conflict);
      }

      if (watched[1].domchg != entries[inactive[1]]) {
        unlinkWatchedLiteral(2 * conflict + 1);
        watched[1].domchg = entries[inactive[1]];
        linkWatchedLiteral(2 * conflict + 1);
      }

      return;
    }
  }
}

BeersDomain::CutpoolPropagation::CutpoolPropagation(BeersInt cutpoolindex,
                                                    BeersDomain* domain,
                                                    BeersCutPool& cutpool_)
    : cutpoolindex(cutpoolindex), domain(domain), cutpool(&cutpool_) {
  cutpool->addPropagationDomain(this);
  // The pool can already hold cuts when the domain registers, for example
  // when the global domain is rebuilt after presolve returned a restart's cuts
  // to the pool.  Take them up as if they had been added after the
  // registration; without that the activity arrays miss them.
  const BeersDynamicRowMatrix& matrix = cutpool->getMatrix();
  for (BeersInt cut = 0; cut != matrix.getNumRows(); ++cut)
    if (matrix.getRowStart(cut) != -1)
      cutAdded(cut, matrix.columnsLinked(cut));
}

BeersDomain::CutpoolPropagation::CutpoolPropagation(
    const CutpoolPropagation& other)
    : cutpoolindex(other.cutpoolindex),
      domain(other.domain),
      cutpool(other.cutpool),
      activitycuts_(other.activitycuts_),
      activitycutsinf_(other.activitycutsinf_),
      propagatecutflags_(other.propagatecutflags_),
      propagatecutinds_(other.propagatecutinds_),
      capacityThreshold_(other.capacityThreshold_) {
  if (!domain->mipsolver->mipdata_->parallelLockActive() ||
      cutpool != &domain->mipsolver->mipdata_->getCutPool())
    cutpool->addPropagationDomain(this);
}

// Warning: When a domain is copy-assigned, e.g., in `resetLocalDomain`,
// with the line `localdom = getDomain()`, then it is going to notify
// all cut / conflict pools that the original was propagating.
// This would be non-deterministic in the order in which the global
// pool gets notified. Currently, such code is only run in serial.

BeersDomain::CutpoolPropagation& BeersDomain::CutpoolPropagation::operator=(
    const CutpoolPropagation& other) {
  if (this == &other) return *this;
  if (cutpool) cutpool->removePropagationDomain(this);
  cutpoolindex = other.cutpoolindex;
  domain = other.domain;
  cutpool = other.cutpool;
  activitycuts_ = other.activitycuts_;
  activitycutsinf_ = other.activitycutsinf_;
  propagatecutflags_ = other.propagatecutflags_;
  propagatecutinds_ = other.propagatecutinds_;
  capacityThreshold_ = other.capacityThreshold_;
  assert(!domain->mipsolver->mipdata_->parallelLockActive());
  if (cutpool) cutpool->addPropagationDomain(this);
  return *this;
}

BeersDomain::CutpoolPropagation::~CutpoolPropagation() {
  cutpool->removePropagationDomain(this);
}

void BeersDomain::CutpoolPropagation::recomputeCapacityThreshold(BeersInt cut) {
  BeersInt start = cutpool->getMatrix().getRowStart(cut);
  BeersInt end = cutpool->getMatrix().getRowEnd(cut);
  const BeersInt* arindex = cutpool->getMatrix().getARindex();
  const double* arvalue = cutpool->getMatrix().getARvalue();
  capacityThreshold_[cut] = -domain->feastol();
  for (BeersInt i = start; i < end; ++i) {
    if (domain->col_upper_[arindex[i]] == domain->col_lower_[arindex[i]])
      continue;

    double threshold =
        std::fabs(arvalue[i]) * domain->boundRange(domain->col_upper_[arindex[i]],
                                           domain->col_lower_[arindex[i]],
                                           domain->feastol(),
                                           domain->variableType(arindex[i]));

    capacityThreshold_[cut] =
        std::max({capacityThreshold_[cut], threshold, domain->feastol()});
  }
}

void BeersDomain::CutpoolPropagation::cutAdded(BeersInt cut, bool propagate) {
  if (!propagate) {
    if (domain != &domain->mipsolver->mipdata_->getDomain()) return;
    BeersInt start = cutpool->getMatrix().getRowStart(cut);
    BeersInt end = cutpool->getMatrix().getRowEnd(cut);
    const BeersInt* arindex = cutpool->getMatrix().getARindex();
    const double* arvalue = cutpool->getMatrix().getARvalue();

    if (BeersInt(activitycuts_.size()) <= cut) {
      activitycuts_.resize(cut + 1);
      activitycutsinf_.resize(cut + 1);
      propagatecutflags_.resize(cut + 1, 2);
      capacityThreshold_.resize(cut + 1);
    }

    propagatecutflags_[cut] &= ~uint8_t{2};
    domain->computeMinActivity(start, end, arindex, arvalue,
                               activitycutsinf_[cut], activitycuts_[cut]);
  } else {
    BeersInt start = cutpool->getMatrix().getRowStart(cut);
    BeersInt end = cutpool->getMatrix().getRowEnd(cut);
    const BeersInt* arindex = cutpool->getMatrix().getARindex();
    const double* arvalue = cutpool->getMatrix().getARvalue();

    if (BeersInt(activitycuts_.size()) <= cut) {
      activitycuts_.resize(cut + 1);
      activitycutsinf_.resize(cut + 1);
      propagatecutflags_.resize(cut + 1, 2);
      capacityThreshold_.resize(cut + 1);
    }

    propagatecutflags_[cut] &= ~uint8_t{2};
    domain->computeMinActivity(start, end, arindex, arvalue,
                               activitycutsinf_[cut], activitycuts_[cut]);

    recomputeCapacityThreshold(cut);
    markPropagateCut(cut);
  }
}

void BeersDomain::CutpoolPropagation::cutDeleted(
    BeersInt cut, bool deletedOnlyForPropagation) {
  if (deletedOnlyForPropagation &&
      domain == &domain->mipsolver->mipdata_->getDomain()) {
    assert(domain->branchPos_.empty());
    return;
  }

  if (cut < (BeersInt)propagatecutflags_.size()) propagatecutflags_[cut] |= 2;
}

void BeersDomain::CutpoolPropagation::markPropagateCut(BeersInt cut) {
  if (!propagatecutflags_[cut] &&
      (activitycutsinf_[cut] == 1 ||
       (cutpool->getRhs()[cut] - double(activitycuts_[cut]) <=
        capacityThreshold_[cut]))) {
    propagatecutinds_.push_back(cut);
    propagatecutflags_[cut] |= 1;
  }
}

void BeersDomain::CutpoolPropagation::updateActivityLbChange(
    BeersInt col, double oldbound, double newbound, bool threshold,
    bool activity, bool infeasdomain) {
  if (!infeasdomain) assert(!domain->infeasible_);

  if (newbound < oldbound && threshold) {
    cutpool->getMatrix().forEachNegativeColumnEntry(
        col, [&](BeersInt row, double val) {
          domain->updateThresholdLbChange(col, newbound, val,
                                          capacityThreshold_[row]);
          return true;
        });
  }

  if (!activity) return;

  if (!infeasdomain) {
    cutpool->getMatrix().forEachPositiveColumnEntry(
        col, [&](BeersInt row, double val) {
          assert(val > 0);
          BeersCDouble deltamin = computeDelta(
              val, oldbound, newbound, -kBeersInf, activitycutsinf_[row]);
          activitycuts_[row] += deltamin;

          if (deltamin <= 0) {
            domain->updateThresholdLbChange(col, newbound, val,
                                            capacityThreshold_[row]);
            return true;
          }

          if (activitycutsinf_[row] == 0 &&
              activitycuts_[row] - cutpool->getRhs()[row] >
                  domain->mipsolver->mipdata_->feastol) {
            domain->mipsolver->mipdata_->debugSolution.nodePruned(*domain);
            domain->infeasible_ = true;
            domain->infeasible_pos = domain->domchgstack_.size();
            domain->infeasible_reason = Reason::cut(cutpoolindex, row);
            return false;
          }

          markPropagateCut(row);

          return true;
        });
  }

  if (domain->infeasible_) {
    // assert(domain->infeasible_reason.type == cutpoolindex);
    assert(domain->infeasible_reason.index >= 0);
    std::swap(oldbound, newbound);
    cutpool->getMatrix().forEachPositiveColumnEntry(
        col, [&](BeersInt row, double val) {
          assert(val > 0);
          activitycuts_[row] += computeDelta(val, oldbound, newbound,
                                             -kBeersInf, activitycutsinf_[row]);

          if (domain->infeasible_reason.index == row &&
              domain->infeasible_reason.type == cutpoolindex)
            return false;

          return true;
        });
  }
}

void BeersDomain::CutpoolPropagation::updateActivityUbChange(
    BeersInt col, double oldbound, double newbound, bool threshold,
    bool activity, bool infeasdomain) {
  if (!infeasdomain) assert(!domain->infeasible_);

  if (newbound > oldbound && threshold) {
    cutpool->getMatrix().forEachPositiveColumnEntry(
        col, [&](BeersInt row, double val) {
          domain->updateThresholdUbChange(col, newbound, val,
                                          capacityThreshold_[row]);
          return true;
        });
  }

  if (!activity) return;

  if (!infeasdomain) {
    cutpool->getMatrix().forEachNegativeColumnEntry(
        col, [&](BeersInt row, double val) {
          assert(val < 0);
          BeersCDouble deltamin = computeDelta(
              val, oldbound, newbound, kBeersInf, activitycutsinf_[row]);

          activitycuts_[row] += deltamin;

          if (deltamin <= 0) {
            domain->updateThresholdUbChange(col, newbound, val,
                                            capacityThreshold_[row]);
            return true;
          }

          if (activitycutsinf_[row] == 0 &&
              activitycuts_[row] - cutpool->getRhs()[row] >
                  domain->mipsolver->mipdata_->feastol) {
            domain->mipsolver->mipdata_->debugSolution.nodePruned(*domain);
            domain->infeasible_ = true;
            domain->infeasible_pos = domain->domchgstack_.size();
            domain->infeasible_reason = Reason::cut(cutpoolindex, row);
            return false;
          }

          markPropagateCut(row);

          return true;
        });
  }

  if (domain->infeasible_) {
    // assert(domain->infeasible_reason.type == cutpoolindex);
    assert(domain->infeasible_reason.index >= 0);
    std::swap(oldbound, newbound);
    cutpool->getMatrix().forEachNegativeColumnEntry(
        col, [&](BeersInt row, double val) {
          assert(val < 0);
          activitycuts_[row] += computeDelta(val, oldbound, newbound, kBeersInf,
                                             activitycutsinf_[row]);

          if (domain->infeasible_reason.index == row &&
              domain->infeasible_reason.type == cutpoolindex)
            return false;

          return true;
        });
  }
}

namespace beers {
template <>
struct RbTreeTraits<
    BeersDomain::ObjectivePropagation::ObjectiveContributionTree> {
  using KeyType = std::pair<double, BeersInt>;
  using LinkType = BeersInt;
};
}  // namespace highs

class BeersDomain::ObjectivePropagation::ObjectiveContributionTree
    : public beers::CacheMinRbTree<ObjectiveContributionTree> {
  std::vector<ObjectiveContribution>& nodes;

 public:
  ObjectiveContributionTree(ObjectivePropagation* objProp, BeersInt partition)
      : beers::CacheMinRbTree<ObjectiveContributionTree>(
            objProp->contributionPartitionSets[partition].first,
            objProp->contributionPartitionSets[partition].second),
        nodes(objProp->objectiveLowerContributions) {}

  beers::RbTreeLinks<BeersInt>& getRbTreeLinks(BeersInt node) {
    return nodes[node].links;
  }

  const beers::RbTreeLinks<BeersInt>& getRbTreeLinks(BeersInt node) const {
    return nodes[node].links;
  }

  std::pair<double, BeersInt> getKey(BeersInt node) const {
    return std::make_pair(-nodes[node].contribution, nodes[node].col);
  }
};

BeersDomain::ObjectivePropagation::ObjectivePropagation(BeersDomain* domain)
    : domain(domain),
      objFunc(&domain->mipsolver->mipdata_->objectiveFunction),
      cost(domain->mipsolver->model_->col_cost_.data()) {
  const auto& objNonzeros = objFunc->getObjectiveNonzeros();
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();

  BeersInt numPartitions = objFunc->getNumCliquePartitions();

  if (numPartitions != 0) {
    propagationConsBuffer = objFunc->getObjectiveValuesPacked();
    partitionCliqueData.resize(objFunc->getNumCliquePartitions());
  }

  isPropagated = false;
  capacityThreshold = kBeersInf;
  objectiveLower = 0.0;
  numInfObjLower = 0;
  objectiveLowerContributions.resize(partitionStarts[numPartitions]);
  contributionPartitionSets.resize(numPartitions,
                                   std::make_pair(BeersInt{-1}, BeersInt{-1}));

  // for each clique partition first set up all columns as contributing with
  // their largest possible value and then remove the largest contribution of
  // each clique partition. For these columns we do not need to check for finite
  // bounds as they must be binary. We do not assume, however, that they must be
  // unfixed but could be fixed to 0 or 1. We maintain a heap that fulfills the
  // invariant that the largest column may be not fixed to its value with the
  // larger contribution.
  for (BeersInt i = 0; i < numPartitions; ++i) {
    ObjectiveContributionTree contributionTree(this, i);
    partitionCliqueData[i].rhs = 1;
    for (BeersInt j = partitionStarts[i]; j < partitionStarts[i + 1]; ++j) {
      BeersInt col = objNonzeros[j];
      objectiveLowerContributions[j].col = col;
      objectiveLowerContributions[j].partition = i;
      if (cost[col] > 0.0) {
        objectiveLower += cost[col];
        objectiveLowerContributions[j].contribution = cost[col];
        partitionCliqueData[i].rhs -= 1;
        if (domain->col_lower_[col] == 0.0) contributionTree.link(j);
      } else {
        objectiveLowerContributions[j].contribution = -cost[col];
        if (domain->col_upper_[col] == 1.0) contributionTree.link(j);
      }
    }

    BeersInt worstPos = contributionTree.first();
    if (worstPos != -1)
      objectiveLower -= objectiveLowerContributions[worstPos].contribution;
  }

  // add contribution of remaining objective nonzeros
  const BeersInt numObjNz = objNonzeros.size();
  for (BeersInt i = partitionStarts[numPartitions]; i < numObjNz; ++i) {
    BeersInt col = objNonzeros[i];
    if (cost[col] > 0.0) {
      if (domain->col_lower_[col] == -kBeersInf)
        ++numInfObjLower;
      else
        objectiveLower +=
            static_cast<BeersCDouble>(domain->col_lower_[col]) * cost[col];
    } else {
      if (domain->col_upper_[col] == kBeersInf)
        ++numInfObjLower;
      else
        objectiveLower +=
            static_cast<BeersCDouble>(domain->col_upper_[col]) * cost[col];
    }
  }

  recomputeCapacityThreshold();
  debugCheckObjectiveLower();
}

void BeersDomain::ObjectivePropagation::getPropagationConstraint(
    BeersInt domchgStackSize, const double*& vals, const BeersInt*& inds,
    BeersInt& len, double& rhs, BeersInt domchgCol) {
  const BeersInt numPartitions = objFunc->getNumCliquePartitions();
  inds = objFunc->getObjectiveNonzeros().data();
  len = objFunc->getObjectiveNonzeros().size();
  if (numPartitions == 0) {
    vals = objFunc->getObjectiveValuesPacked().data();
    rhs = domain->mipsolver->mipdata_->upper_limit;
    return;
  }
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();

  BeersCDouble tmpRhs = domain->mipsolver->mipdata_->upper_limit;
  for (BeersInt i = 0; i < numPartitions; ++i) {
    BeersInt start = partitionStarts[i];
    BeersInt end = partitionStarts[i + 1];
    double largest = 0.0;
    for (BeersInt j = start; j < end; ++j) {
      BeersInt c = inds[j];
      BeersInt pos;
      // skip the column we might want to explain a bound change for and take
      // the second largest column instead.
      if (c == domchgCol) continue;
      if (cost[c] > 0) {
        double lb = domain->getColLowerPos(c, domchgStackSize, pos);
        if (lb < 1) largest = std::max(largest, cost[c]);
      } else {
        double ub = domain->getColUpperPos(c, domchgStackSize, pos);
        if (ub > 0) largest = std::max(largest, -cost[c]);
      }
    }

    tmpRhs += static_cast<BeersCDouble>(largest) * partitionCliqueData[i].rhs;
    if (partitionCliqueData[i].multiplier != largest) {
      partitionCliqueData[i].multiplier = largest;
      const auto& packedObjVals = objFunc->getObjectiveValuesPacked();
      for (BeersInt j = start; j < end; ++j)
        propagationConsBuffer[j] =
            packedObjVals[j] - std::copysign(largest, packedObjVals[j]);
    }
  }

  vals = propagationConsBuffer.data();
  rhs = double(tmpRhs);
}

void BeersDomain::ObjectivePropagation::recomputeCapacityThreshold() {
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();
  BeersInt numPartitions = objFunc->getNumCliquePartitions();

  capacityThreshold = -domain->feastol();
  for (BeersInt i = 0; i < numPartitions; ++i) {
    ObjectiveContributionTree contributionTree(this, i);
    BeersInt worstPos = contributionTree.first();
    if (worstPos == -1) continue;
    if (domain->isFixed(objectiveLowerContributions[worstPos].col)) continue;

    double contribution = objectiveLowerContributions[worstPos].contribution;
    BeersInt bestPos = contributionTree.last();
    if (bestPos != worstPos)
      contribution -= objectiveLowerContributions[bestPos].contribution;

    capacityThreshold =
        std::max(capacityThreshold, contribution * (1.0 - domain->feastol()));
  }

  const auto& objNonzeros = objFunc->getObjectiveNonzeros();
  const BeersInt numObjNzs = objNonzeros.size();
  for (BeersInt i = partitionStarts[numPartitions]; i < numObjNzs; ++i) {
    BeersInt col = objNonzeros[i];

    capacityThreshold = std::max(
        capacityThreshold,
        std::fabs(cost[col]) *
            domain->boundRange(domain->col_upper_[col], domain->col_lower_[col],
                       domain->feastol(), domain->variableType(col)));
  }
}

void BeersDomain::ObjectivePropagation::updateActivityLbChange(
    BeersInt col, double oldbound, double newbound) {
  if (cost[col] <= 0.0) {
    if (cost[col] != 0.0 && newbound < oldbound) {
      capacityThreshold =
          std::max(capacityThreshold,
                   -cost[col] * domain->boundRange(domain->col_upper_[col], newbound,
                                           domain->feastol(),
                                           domain->variableType(col)));
      isPropagated = false;
    }
    debugCheckObjectiveLower();
    return;
  }

  isPropagated = false;

  BeersInt partitionPos = objFunc->getColCliquePartition(col);
  if (partitionPos == -1) {
    if (oldbound == -kBeersInf)
      --numInfObjLower;
    else
      objectiveLower -= static_cast<BeersCDouble>(oldbound) * cost[col];

    if (newbound == -kBeersInf)
      ++numInfObjLower;
    else
      objectiveLower += static_cast<BeersCDouble>(newbound) * cost[col];

    debugCheckObjectiveLower();

    if (newbound < oldbound) {
      capacityThreshold = std::max(
          capacityThreshold,
          cost[col] * domain->boundRange(domain->col_upper_[col],
                                 domain->col_lower_[col], domain->feastol(),
                                 domain->variableType(col)));
    } else if (numInfObjLower == 0 &&
               objectiveLower > domain->mipsolver->mipdata_->upper_limit) {
      domain->infeasible_ = true;
      domain->infeasible_pos = domain->domchgstack_.size();
      domain->infeasible_reason = Reason::objective();
      updateActivityLbChange(col, newbound, oldbound);
    }
  } else {
    if (newbound == 0.0) {
      assert(oldbound == 1.0);
      // binary lower bound of variable in clique partition is relaxed to 0
      BeersInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      BeersInt currFirst = contributionTree.first();

      contributionTree.link(partitionPos);

      double oldContribution = 0.0;
      if (currFirst != -1)
        oldContribution = objectiveLowerContributions[currFirst].contribution;

      if (partitionPos == contributionTree.first() &&
          objectiveLowerContributions[partitionPos].contribution !=
              oldContribution) {
        objectiveLower += oldContribution;
        objectiveLower -=
            objectiveLowerContributions[partitionPos].contribution;

        // update the capacity threshold with the difference of the new highest
        // contribution position to the lowest contribution as the column with
        // the lowest contribution can be fixed to its bound that yields the
        // highest objective value.
        BeersInt bestPos = contributionTree.last();
        double delta = objectiveLowerContributions[partitionPos].contribution;
        if (bestPos != partitionPos)
          delta -= objectiveLowerContributions[bestPos].contribution;
        capacityThreshold =
            std::max(delta * (1.0 - domain->feastol()), capacityThreshold);
      } else {
        // the new linked column could be the one with the new lowest
        // contribution so update the capacity threshold to ensure propagation
        // runs when it can be fixed to the bound that yields the highest
        // objective value
        capacityThreshold =
            std::max((oldContribution -
                      objectiveLowerContributions[partitionPos].contribution) *
                         (1.0 - domain->feastol()),
                     capacityThreshold);
      }

      debugCheckObjectiveLower();
    } else {
      // binary lower bound of variable in clique partition is tightened to 1
      assert(oldbound == 0.0);
      assert(newbound == 1.0);

      BeersInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      bool wasFirst = contributionTree.first() == partitionPos;
      if (wasFirst)
        objectiveLower +=
            objectiveLowerContributions[partitionPos].contribution;

      contributionTree.unlink(partitionPos);

      if (wasFirst) {
        BeersInt newWorst = contributionTree.first();
        if (newWorst != -1)
          objectiveLower -= objectiveLowerContributions[newWorst].contribution;
      }

      debugCheckObjectiveLower();

      if (numInfObjLower == 0 &&
          objectiveLower > domain->mipsolver->mipdata_->upper_limit) {
        domain->infeasible_ = true;
        domain->infeasible_pos = domain->domchgstack_.size();
        domain->infeasible_reason = Reason::objective();
        updateActivityLbChange(col, newbound, oldbound);
      }
    }
  }
}

void BeersDomain::ObjectivePropagation::updateActivityUbChange(
    BeersInt col, double oldbound, double newbound) {
  if (cost[col] >= 0.0) {
    if (cost[col] != 0.0 && newbound > oldbound) {
      capacityThreshold = std::max(
          capacityThreshold,
          cost[col] * domain->boundRange(newbound, domain->col_lower_[col],
                                 domain->feastol(), domain->variableType(col)));
      isPropagated = false;
    }
    debugCheckObjectiveLower();
    return;
  }

  isPropagated = false;

  BeersInt partitionPos = objFunc->getColCliquePartition(col);
  if (partitionPos == -1) {
    if (oldbound == kBeersInf)
      --numInfObjLower;
    else
      objectiveLower -= static_cast<BeersCDouble>(oldbound) * cost[col];

    if (newbound == kBeersInf)
      ++numInfObjLower;
    else
      objectiveLower += static_cast<BeersCDouble>(newbound) * cost[col];

    debugCheckObjectiveLower();

    if (newbound > oldbound) {
      capacityThreshold = std::max(
          capacityThreshold,
          -cost[col] * domain->boundRange(domain->col_upper_[col],
                                  domain->col_lower_[col], domain->feastol(),
                                  domain->variableType(col)));
    } else if (numInfObjLower == 0 &&
               objectiveLower > domain->mipsolver->mipdata_->upper_limit) {
      domain->infeasible_ = true;
      domain->infeasible_pos = domain->domchgstack_.size();
      domain->infeasible_reason = Reason::objective();
      updateActivityUbChange(col, newbound, oldbound);
    }
  } else {
    if (newbound == 1.0) {
      assert(oldbound == 0.0);
      // binary upper bound of variable in clique partition is relaxed to 1
      BeersInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      BeersInt currFirst = contributionTree.first();

      contributionTree.link(partitionPos);

      double oldContribution = 0.0;
      if (currFirst != -1)
        oldContribution = objectiveLowerContributions[currFirst].contribution;

      if (partitionPos == contributionTree.first() &&
          objectiveLowerContributions[partitionPos].contribution !=
              oldContribution) {
        objectiveLower += oldContribution;
        objectiveLower -=
            objectiveLowerContributions[partitionPos].contribution;

        // update the capacity threshold with the difference of the new highest
        // contribution position to the lowest contribution as the column with
        // the lowest contribution can be fixed to its bound that yields the
        // highest objective value.
        BeersInt bestPos = contributionTree.last();
        double delta = objectiveLowerContributions[partitionPos].contribution;
        if (bestPos != partitionPos)
          delta -= objectiveLowerContributions[bestPos].contribution;
        capacityThreshold =
            std::max(delta * (1.0 - domain->feastol()), capacityThreshold);
      } else {
        // the new linked column could be the one with the new lowest
        // contribution so update the capacity threshold to ensure propagation
        // runs when it can be fixed to the bound that yields the highest
        // objective value
        capacityThreshold =
            std::max((oldContribution -
                      objectiveLowerContributions[partitionPos].contribution) *
                         (1.0 - domain->feastol()),
                     capacityThreshold);
      }

      debugCheckObjectiveLower();
    } else {
      // binary upper bound of variable in clique partition is tightened to 0
      assert(oldbound == 1.0);
      assert(newbound == 0.0);
      BeersInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      bool wasFirst = contributionTree.first() == partitionPos;
      if (wasFirst)
        objectiveLower +=
            objectiveLowerContributions[partitionPos].contribution;

      contributionTree.unlink(partitionPos);

      if (wasFirst) {
        BeersInt newWorst = contributionTree.first();
        if (newWorst != -1)
          objectiveLower -= objectiveLowerContributions[newWorst].contribution;
      }

      debugCheckObjectiveLower();

      if (numInfObjLower == 0 &&
          objectiveLower > domain->mipsolver->mipdata_->upper_limit) {
        domain->infeasible_ = true;
        domain->infeasible_pos = domain->domchgstack_.size();
        domain->infeasible_reason = Reason::objective();
        updateActivityUbChange(col, newbound, oldbound);
      }
    }
  }
}

bool BeersDomain::ObjectivePropagation::shouldBePropagated() const {
  if (isPropagated) return false;
  if (numInfObjLower > 1) return false;
  if (domain->infeasible_) return false;
  double upperLimit = domain->mipsolver->mipdata_->upper_limit;
  if (upperLimit == kBeersInf) return false;
  if (upperLimit - double(objectiveLower) > capacityThreshold) return false;

  return true;
}

void BeersDomain::ObjectivePropagation::debugCheckObjectiveLower() const {
#ifndef NDEBUG
  if (domain->infeasible_) return;
  BeersCDouble lowerFromScratch = 0.0;
  BeersInt numInf = 0;
  const BeersInt numPartitions = objFunc->getNumCliquePartitions();
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();
  const auto& objNonzeros = objFunc->getObjectiveNonzeros();

  const BeersInt numObjNzs = objNonzeros.size();
  for (BeersInt i = 0; i < numPartitions; ++i) {
    BeersInt start = partitionStarts[i];
    BeersInt end = partitionStarts[i + 1];
    double largest = 0.0;
    for (BeersInt j = start; j < end; ++j) {
      BeersInt c = objNonzeros[j];
      if (cost[c] > 0) {
        lowerFromScratch += cost[c];

        if (domain->col_lower_[c] < 1) largest = std::max(largest, cost[c]);
      } else {
        if (domain->col_upper_[c] > 0) largest = std::max(largest, -cost[c]);
      }
    }
    lowerFromScratch -= largest;
  }

  for (BeersInt i = partitionStarts[numPartitions]; i < numObjNzs; ++i) {
    BeersInt col = objNonzeros[i];
    if (cost[col] > 0) {
      if (domain->col_lower_[col] > -kBeersInf)
        lowerFromScratch +=
            static_cast<BeersCDouble>(domain->col_lower_[col]) * cost[col];
      else
        ++numInf;
    } else {
      if (domain->col_upper_[col] < kBeersInf)
        lowerFromScratch +=
            static_cast<BeersCDouble>(domain->col_upper_[col]) * cost[col];
      else
        ++numInf;
    }
  }
  assert(std::fabs(double(lowerFromScratch - objectiveLower)) <=
         domain->feastol());
  assert(numInf == numInfObjLower);
#endif
}

void BeersDomain::ObjectivePropagation::propagate() {
  if (!shouldBePropagated()) return;

  debugCheckObjectiveLower();

  const double upperLimit = domain->mipsolver->mipdata_->upper_limit;
  if (numInfObjLower == 0 && objectiveLower > upperLimit) {
    domain->infeasible_ = true;
    domain->infeasible_pos = domain->domchgstack_.size();
    domain->infeasible_reason = Reason::objective();
    return;
  }

  const auto& objNonzeros = objFunc->getObjectiveNonzeros();

  BeersCDouble capacity = upperLimit - objectiveLower;
  if (numInfObjLower == 1) {
    // Scan non-binary columns for infinite bound contribution until the one
    // column that contributes with an infinite bound is found which is the only
    // column that can be propagated
    BeersInt numCol = objNonzeros.size();
    for (BeersInt i = objFunc->getNumBinariesInObjective(); i < numCol; ++i) {
      BeersInt col = objNonzeros[i];
      if ((cost[col] > 0 && domain->col_lower_[col] != -kBeersInf) ||
          (cost[col] < 0 && domain->col_upper_[col] != kBeersInf))
        continue;
      domain->checkChangeBound(
          cost[col] > 0 ? BeersBoundType::kUpper : BeersBoundType::kLower, col,
          capacity / cost[col], Reason::objective());
      break;
    }
  } else {
    BeersInt numPartitions = objFunc->getNumCliquePartitions();
    while (true) {
      BeersInt numBoundChanges = 0;
      for (BeersInt i = 0; i < numPartitions; ++i) {
        ObjectiveContributionTree contributionTree(this, i);
        BeersInt worst = contributionTree.first();
        if (worst == -1) continue;

        double contribution = objectiveLowerContributions[worst].contribution;

        BeersInt secondWorst = contributionTree.successor(worst);
        if (secondWorst != -1)
          contribution -= objectiveLowerContributions[secondWorst].contribution;

        // the upper limit already uses a tolerance, so we can do a hard cutoff
        if (contribution > capacity) {
          BeersInt col = objectiveLowerContributions[worst].col;
          if (cost[col] > 0) {
            if (domain->col_upper_[col] > 0.0) {
              numBoundChanges++;
              domain->changeBound(BeersBoundType::kUpper, col, 0.0,
                                  Reason::objective());
              if (domain->infeasible_) break;
            }
          } else {
            if (domain->col_lower_[col] < 1.0) {
              numBoundChanges++;
              domain->changeBound(BeersBoundType::kLower, col, 1.0,
                                  Reason::objective());
              if (domain->infeasible_) break;
            }
          }
        } else if (secondWorst != -1) {
          // it might be that we can the column with the lowest possible
          // contribution to its bound value that yields the highest objective
          // contribution.
          BeersInt best = contributionTree.last();
          while (best != contributionTree.first()) {
            // difference to the column with the highest contribution is the
            // objective increase when fixing the column to its bound with the
            // lowest objective contribution. Due to the clique information that
            // means the current column with the highest contribution will
            // contribute with its worst bound.
            if (objectiveLowerContributions[contributionTree.first()]
                        .contribution -
                    objectiveLowerContributions[best].contribution >
                capacity) {
              BeersInt col = objectiveLowerContributions[best].col;
              if (cost[col] > 0) {
                assert(domain->col_lower_[col] < 1.0);
                numBoundChanges++;
                domain->changeBound(BeersBoundType::kLower, col, 1.0,
                                    Reason::objective());
                if (domain->infeasible_) break;
              } else {
                assert(domain->col_upper_[col] > 0.0);
                numBoundChanges++;
                domain->changeBound(BeersBoundType::kUpper, col, 0.0,
                                    Reason::objective());
                if (domain->infeasible_) break;
              }
            } else
              break;

            best = contributionTree.last();
          }

          if (domain->infeasible_) break;
        }
      }

      if (domain->infeasible_) break;

      const BeersInt numObjNzs = objNonzeros.size();
      for (BeersInt i = objFunc->getCliquePartitionStarts()[numPartitions];
           i < numObjNzs; ++i) {
        BeersInt col = objNonzeros[i];

        if (cost[col] > 0) {
          if (domain->checkChangeBound(
                  BeersBoundType::kUpper, col,
                  (capacity +
                   static_cast<BeersCDouble>(domain->col_lower_[col]) *
                       cost[col]) /
                      cost[col],
                  Reason::objective()))
            numBoundChanges++;
        } else {
          if (domain->checkChangeBound(
                  BeersBoundType::kLower, col,
                  (capacity +
                   static_cast<BeersCDouble>(domain->col_upper_[col]) *
                       cost[col]) /
                      cost[col],
                  Reason::objective()))
            numBoundChanges++;
        }
        if (domain->infeasible_) break;
      }
      if (domain->infeasible_) break;

      if (numBoundChanges == 0) break;
      capacity = upperLimit - objectiveLower;
    }
  }

  recomputeCapacityThreshold();
  isPropagated = true;
}

void BeersDomain::computeMinActivity(BeersInt start, BeersInt end,
                                     const BeersInt* ARindex,
                                     const double* ARvalue, BeersInt& ninfmin,
                                     BeersCDouble& activitymin) const {
  if (infeasible_) {
    activitymin = 0.0;
    ninfmin = 0;
    for (BeersInt j = start; j != end; ++j) {
      BeersInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      BeersInt tmp;
      double lb = getColLowerPos(col, infeasible_pos - 1, tmp);
      double ub = getColUpperPos(col, infeasible_pos - 1, tmp);
      BeersCDouble contributionmin = activityContributionMin(val, lb, ub);

      if (contributionmin == -kBeersInf)
        ++ninfmin;
      else
        activitymin += contributionmin;
    }

  } else {
    activitymin = 0.0;
    ninfmin = 0;
    for (BeersInt j = start; j != end; ++j) {
      BeersInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      BeersCDouble contributionmin =
          activityContributionMin(val, col_lower_[col], col_upper_[col]);

      if (contributionmin == -kBeersInf)
        ++ninfmin;
      else
        activitymin += contributionmin;
    }
  }
  activitymin.renormalize();
}

void BeersDomain::computeMaxActivity(BeersInt start, BeersInt end,
                                     const BeersInt* ARindex,
                                     const double* ARvalue, BeersInt& ninfmax,
                                     BeersCDouble& activitymax) const {
  if (infeasible_) {
    activitymax = 0.0;
    ninfmax = 0;
    for (BeersInt j = start; j != end; ++j) {
      BeersInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      BeersInt tmp;
      double lb = getColLowerPos(col, infeasible_pos - 1, tmp);
      double ub = getColUpperPos(col, infeasible_pos - 1, tmp);
      BeersCDouble contributionmin = activityContributionMax(val, lb, ub);

      if (contributionmin == kBeersInf)
        ++ninfmax;
      else
        activitymax += contributionmin;
    }
  } else {
    activitymax = 0.0;
    ninfmax = 0;
    for (BeersInt j = start; j != end; ++j) {
      BeersInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      BeersCDouble contributionmin =
          activityContributionMax(val, col_lower_[col], col_upper_[col]);

      if (contributionmin == kBeersInf)
        ++ninfmax;
      else
        activitymax += contributionmin;
    }
  }
  activitymax.renormalize();
}

double BeersDomain::adjustedUb(BeersInt col, BeersCDouble boundVal,
                               bool& accept) const {
  double bound;

  if (mipsolver->isColIntegral(col)) {
    bound = static_cast<double>(floor(boundVal + mipsolver->mipdata_->feastol));
    accept = bound < col_upper_[col] &&
             col_upper_[col] - bound >
                 1000.0 * mipsolver->mipdata_->feastol * std::fabs(bound);
  } else {
    if (std::fabs(double(boundVal) - col_lower_[col]) <=
        mipsolver->mipdata_->epsilon)
      bound = col_lower_[col];
    else
      bound = double(boundVal);
    if (col_upper_[col] == kBeersInf)
      accept = true;
    else if (bound + 1000.0 * mipsolver->mipdata_->feastol < col_upper_[col]) {
      double relativeImprove = col_upper_[col] - bound;
      if (col_lower_[col] != -kBeersInf)
        relativeImprove /= col_upper_[col] - col_lower_[col];
      else
        relativeImprove /=
            std::max(std::fabs(col_upper_[col]), std::fabs(bound));
      accept = relativeImprove >= 0.3;
    } else
      accept = false;
  }

  return bound;
}

double BeersDomain::adjustedLb(BeersInt col, BeersCDouble boundVal,
                               bool& accept) const {
  double bound;

  if (mipsolver->isColIntegral(col)) {
    bound = static_cast<double>(ceil(boundVal - mipsolver->mipdata_->feastol));
    accept = bound > col_lower_[col] &&
             bound - col_lower_[col] >
                 1000.0 * mipsolver->mipdata_->feastol * std::fabs(bound);
  } else {
    if (std::fabs(col_upper_[col] - double(boundVal)) <=
        mipsolver->mipdata_->epsilon)
      bound = col_upper_[col];
    else
      bound = double(boundVal);
    if (col_lower_[col] == -kBeersInf)
      accept = true;
    else if (bound - 1000.0 * mipsolver->mipdata_->feastol > col_lower_[col]) {
      double relativeImprove = bound - col_lower_[col];
      if (col_upper_[col] != kBeersInf)
        relativeImprove /= col_upper_[col] - col_lower_[col];
      else
        relativeImprove /=
            std::max(std::fabs(col_lower_[col]), std::fabs(bound));
      accept = relativeImprove >= 0.3;
    } else
      accept = false;
  }

  return bound;
}

// The range pre-test of propagateRowUpper/Lower.  With
// no infinite contribution, entry j of a row with slack S (rhs minus minimal
// activity for the upper side, maximal activity minus lhs for the lower side)
// can only move its column's bound by S / |a_j|, from the bound that gives
// its minimal (maximal) contribution towards the other one.  When that move
// is at least the column's whole range, the new bound lands on or beyond the
// opposite bound and adjustedUb / adjustedLb reject it: integral columns use
// the range ceil(ub) - floor(lb), which puts floor(bound + feastol) at or
// above ub (ceil(bound - feastol) at or below lb); continuous columns need the
// move to exceed epsilon as well, so the snap to the old bound cannot apply.
// The test runs in double on S and the range, with a margin of 1e-12 times
// the magnitudes involved -- three orders above every rounding step of the
// double / BeersCDouble paths (each at most a few 2^-52 relative) -- so it
// skips only entries the full computation would reject: the deductions, their
// order and every work counter are those of the full loop.
// BEERS_PROP_ROW_SKIP_SHADOW evaluates the test without skipping and counts
// the entries it would have skipped that the full computation accepts.
namespace {
struct PropRowSkipShadow {
  std::atomic<int64_t> tests{0}, skips{0}, mismatches{0};
  ~PropRowSkipShadow() {
    fprintf(stderr,
            "[prop-row-skip-shadow] tests %lld would-skip %lld mismatches "
            "%lld\n",
            (long long)tests.load(), (long long)skips.load(),
            (long long)mismatches.load());
  }
};
// kOff marks a side that has no pre-test (more than one infinite
// contribution, or the other kind of side); the process-wide mode is kOn,
// or kShadow under BEERS_PROP_ROW_SKIP_SHADOW.
enum class PropRowSkip { kOff, kOn, kShadow };
PropRowSkip propRowSkipMode() {
  static const PropRowSkip mode =
      beers::util::beers_env_on("BEERS_PROP_ROW_SKIP_SHADOW", false)
          ? PropRowSkip::kShadow
          : PropRowSkip::kOn;
  return mode;
}
PropRowSkipShadow& propRowSkipShadow() {
  static PropRowSkipShadow shadow;
  return shadow;
}
constexpr double kPropRowSkipRel = 1e-12;
// True when entry (val, column bounds [lb, ub]) of a row with slack `slack`
// cannot yield an accepted bound change; `rowmargin` is kPropRowSkipRel
// times the magnitudes of the row side and its activity.
// The pre-test also applies adjustedUb / adjustedLb's relative-improvement
// rule for continuous columns with two finite bounds: a candidate bound is
// accepted only if it moves the bound by at least 30 % of the range ub - lb,
// and the move is slack / |a_j|.  A move above 0.7 (1 + 1e-9) of the range
// (on the margin-reduced slack, and above epsilon so the snap to the
// opposite bound cannot apply) leaves a relative improvement below
// 0.3 - 7e-10 and is rejected there.
constexpr double kPropRowSkipRelImprove = 0.7 * (1.0 + 1e-9);
inline bool propRowEntryCannotTighten(double val, double lb, double ub,
                                      bool integral, double slack,
                                      double rowmargin, double epsilon) {
  const double a = std::fabs(val);
  const double margin =
      rowmargin +
      kPropRowSkipRel * a * (std::fabs(lb) + std::fabs(ub) + 1.0);
  if (integral) {
    lb = std::floor(lb);
    ub = std::ceil(ub);
  }
  const double range = a * (ub - lb);  // +inf for an infinite bound
  if (!(range >= 0.0)) return false;   // inconsistent bounds or NaN
  const double s = slack - margin;
  if (!(s > a * epsilon)) return false;
  if (s >= range) return true;
  return !integral && range != kBeersInf &&
         s > kPropRowSkipRelImprove * range;
}

// The same kind of pre-test for a side with one infinite contribution, where only that entry can deduce: its column's
// bound on the side of the infinite contribution is infinite, so the
// candidate (side - finite activity) / a_j tightens the opposite bound.  An
// upper-bound candidate c is rejected by adjustedUb when c + 1000 feastol
// >= ub (continuous; lb is -inf, so no snap and no relative rule applies
// first) or floor(c + feastol) >= ub (integral), which c >= ceil(ub) -
// feastol guarantees; a lower-bound candidate symmetrically when c - 1000
// feastol <= lb, or ceil(c - feastol) <= lb, guaranteed by c <= floor(lb) +
// feastol.  c is evaluated in double from the renormalized activity; the
// margin of 1e-12 times |side| + |activity| (over |a_j|), |c|, the bound and
// 1 is orders above the rounding of that evaluation, of the BeersCDouble
// candidate and of the comparisons in adjustedUb / adjustedLb, so the test
// skips only candidates the full computation rejects.  The sole deduction a
// one-infinity side can make is therefore emitted exactly when it was
// before.  Shadowed by BEERS_PROP_ROW_SKIP_SHADOW like the range pre-test.
namespace {
struct PropRowInfSkipShadow {
  std::atomic<int64_t> tests{0}, skips{0}, mismatches{0};
  ~PropRowInfSkipShadow() {
    fprintf(stderr,
            "[prop-row-inf-skip-shadow] tests %lld would-skip %lld "
            "mismatches %lld\n",
            (long long)tests.load(), (long long)skips.load(),
            (long long)mismatches.load());
  }
};
PropRowInfSkipShadow& propRowInfSkipShadow() {
  static PropRowInfSkipShadow shadow;
  return shadow;
}
// True when the infinite-contribution entry (val, [lb, ub]) of a side with
// right-hand side `side` and finite activity part `act` cannot yield an
// accepted bound change; `upper` selects the deduced bound (upper side and
// val > 0, or lower side and val < 0).
inline bool propRowInfEntryCannotTighten(bool upper, double side, double act,
                                         double val, double lb, double ub,
                                         bool integral, double feastol) {
  const double c = (side - act) / val;
  const double bound = upper ? ub : lb;
  if (std::fabs(bound) == kBeersInf) return false;
  const double margin =
      kPropRowSkipRel * ((std::fabs(side) + std::fabs(act)) / std::fabs(val) +
                         std::fabs(c) + std::fabs(bound) + 1.0);
  if (upper) {
    const double t =
        integral ? std::ceil(ub) - feastol : ub - 1000.0 * feastol;
    return c >= t + margin;
  }
  const double t =
      integral ? std::floor(lb) + feastol : lb + 1000.0 * feastol;
  return c <= t - margin;
}
}  // namespace

// Fused capacity threshold -- a model row that propagate() scans with
// propagateRowUpper / propagateRowLower then rescans in
// recomputeCapacityThreshold, with the same column bounds (the scans are
// const; their deductions are applied afterwards).  The first full scan
// computes the threshold in the same entry order with the same expression,
// so the stored value is bitwise the recomputed one.  Rows with more than
// one infinite contribution on both sides, which neither scan visits, keep
// the separate pass.  BEERS_PROP_FUSED_CAPACITY_SHADOW recomputes the threshold
// after every fused scan, keeps the recomputed value and counts bitwise
// differences.
bool propFusedCapacityShadowOn() {
  static const bool on =
      beers::util::beers_env_on("BEERS_PROP_FUSED_CAPACITY_SHADOW", false);
  return on;
}
struct PropFusedCapacityShadow {
  std::atomic<int64_t> checks{0}, mismatches{0};
  ~PropFusedCapacityShadow() {
    fprintf(stderr,
            "[prop-fused-capacity-shadow] checks %lld mismatches %lld\n",
            (long long)checks.load(), (long long)mismatches.load());
  }
};
void propFusedCapacityShadowCheck(double fused, double recomputed) {
  static PropFusedCapacityShadow shadow;
  shadow.checks.fetch_add(1, std::memory_order_relaxed);
  if (std::memcmp(&fused, &recomputed, sizeof(double)) != 0)
    shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
}
}  // namespace

BeersInt BeersDomain::propagateRowUpper(const BeersInt* Rindex,
                                        const double* Rvalue, BeersInt Rlen,
                                        double Rupper,
                                        const BeersCDouble& minactivity,
                                        BeersInt ninfmin,
                                        BeersDomainChange* boundchgs,
                                        double* capacity) const {
  assert(std::isfinite(double(minactivity)));
  if (ninfmin > 1) return 0;
  const double captol = mipsolver->mipdata_->feastol;
  double cap = -captol;
  BeersInt numchgs = 0;
  const PropRowSkip skipmode =
      ninfmin == 0 ? propRowSkipMode() : PropRowSkip::kOff;
  // The one-infinity side's pre-test (shadowed with the range pre-test).
  const PropRowSkip infskipmode =
      ninfmin == 1 ? propRowSkipMode() : PropRowSkip::kOff;
  const double skipslack = Rupper - double(minactivity);
  const double skiprowmargin =
      kPropRowSkipRel * (std::fabs(Rupper) + std::fabs(double(minactivity)));
  const double skipeps = mipsolver->mipdata_->epsilon;
  for (BeersInt i = 0; i != Rlen; ++i) {
    if (capacity) {
      // recomputeCapacityThreshold's loop body, fused (see propagate())
      const double lb = col_lower_[Rindex[i]], ub = col_upper_[Rindex[i]];
      if (ub != lb) {
        const double threshold =
            std::fabs(Rvalue[i]) *
            boundRange(ub, lb, captol, mipsolver->variableType(Rindex[i]));
        cap = std::max({cap, threshold, captol});
      }
    }
    bool wouldskip = false;
    if (skipmode != PropRowSkip::kOff) {
      wouldskip = propRowEntryCannotTighten(
          Rvalue[i], col_lower_[Rindex[i]], col_upper_[Rindex[i]],
          mipsolver->isColIntegral(Rindex[i]), skipslack, skiprowmargin,
          skipeps);
      if (wouldskip && skipmode == PropRowSkip::kOn) continue;
    }
    const BeersInt numchgsbefore = numchgs;
    BeersCDouble minresact;
    BeersCDouble actcontribution = activityContributionMin(
        Rvalue[i], col_lower_[Rindex[i]], col_upper_[Rindex[i]]);
    bool infskiptest = false;
    if (ninfmin == 1) {
      if (actcontribution != -kBeersInf) continue;
      if (infskipmode != PropRowSkip::kOff) {
        infskiptest = true;
        wouldskip = propRowInfEntryCannotTighten(
            Rvalue[i] > 0, Rupper, double(minactivity), Rvalue[i],
            col_lower_[Rindex[i]], col_upper_[Rindex[i]],
            mipsolver->isColIntegral(Rindex[i]), mipsolver->mipdata_->feastol);
        if (wouldskip && infskipmode == PropRowSkip::kOn) continue;
      }

      minresact = minactivity;
    } else {
      minresact = minactivity - actcontribution;
    }

    BeersCDouble boundVal = (Rupper - minresact) / Rvalue[i];
    if (std::fabs(double(boundVal) * kBeersTiny) > mipsolver->mipdata_->feastol)
      continue;

    if (Rvalue[i] > 0) {
      bool accept;

      double bound = adjustedUb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], BeersBoundType::kUpper};

    } else {
      bool accept;

      double bound = adjustedLb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], BeersBoundType::kLower};
    }
    if (skipmode == PropRowSkip::kShadow) {
      PropRowSkipShadow& shadow = propRowSkipShadow();
      shadow.tests.fetch_add(1, std::memory_order_relaxed);
      if (wouldskip) {
        shadow.skips.fetch_add(1, std::memory_order_relaxed);
        if (numchgs != numchgsbefore)
          shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
      }
    } else if (infskiptest && infskipmode == PropRowSkip::kShadow) {
      PropRowInfSkipShadow& shadow = propRowInfSkipShadow();
      shadow.tests.fetch_add(1, std::memory_order_relaxed);
      if (wouldskip) {
        shadow.skips.fetch_add(1, std::memory_order_relaxed);
        if (numchgs != numchgsbefore)
          shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
      }
    }
  }

  if (capacity) *capacity = cap;
  return numchgs;
}

BeersInt BeersDomain::propagateRowLower(const BeersInt* Rindex,
                                        const double* Rvalue, BeersInt Rlen,
                                        double Rlower,
                                        const BeersCDouble& maxactivity,
                                        BeersInt ninfmax,
                                        BeersDomainChange* boundchgs,
                                        double* capacity) const {
  assert(std::isfinite(double(maxactivity)));
  if (ninfmax > 1) return 0;
  const double captol = mipsolver->mipdata_->feastol;
  double cap = -captol;
  BeersInt numchgs = 0;
  const PropRowSkip skipmode =
      ninfmax == 0 ? propRowSkipMode() : PropRowSkip::kOff;
  // The one-infinity side's pre-test (shadowed with the range pre-test).
  const PropRowSkip infskipmode =
      ninfmax == 1 ? propRowSkipMode() : PropRowSkip::kOff;
  const double skipslack = double(maxactivity) - Rlower;
  const double skiprowmargin =
      kPropRowSkipRel * (std::fabs(Rlower) + std::fabs(double(maxactivity)));
  const double skipeps = mipsolver->mipdata_->epsilon;
  for (BeersInt i = 0; i != Rlen; ++i) {
    if (capacity) {
      // recomputeCapacityThreshold's loop body, fused (see propagate())
      const double lb = col_lower_[Rindex[i]], ub = col_upper_[Rindex[i]];
      if (ub != lb) {
        const double threshold =
            std::fabs(Rvalue[i]) *
            boundRange(ub, lb, captol, mipsolver->variableType(Rindex[i]));
        cap = std::max({cap, threshold, captol});
      }
    }
    bool wouldskip = false;
    if (skipmode != PropRowSkip::kOff) {
      wouldskip = propRowEntryCannotTighten(
          Rvalue[i], col_lower_[Rindex[i]], col_upper_[Rindex[i]],
          mipsolver->isColIntegral(Rindex[i]), skipslack, skiprowmargin,
          skipeps);
      if (wouldskip && skipmode == PropRowSkip::kOn) continue;
    }
    const BeersInt numchgsbefore = numchgs;
    BeersCDouble maxresact;
    BeersCDouble actcontribution = activityContributionMax(
        Rvalue[i], col_lower_[Rindex[i]], col_upper_[Rindex[i]]);
    bool infskiptest = false;
    if (ninfmax == 1) {
      if (actcontribution != kBeersInf) continue;
      if (infskipmode != PropRowSkip::kOff) {
        infskiptest = true;
        wouldskip = propRowInfEntryCannotTighten(
            Rvalue[i] < 0, Rlower, double(maxactivity), Rvalue[i],
            col_lower_[Rindex[i]], col_upper_[Rindex[i]],
            mipsolver->isColIntegral(Rindex[i]), mipsolver->mipdata_->feastol);
        if (wouldskip && infskipmode == PropRowSkip::kOn) continue;
      }

      maxresact = maxactivity;
    } else {
      maxresact = maxactivity - actcontribution;
    }

    BeersCDouble boundVal = (Rlower - maxresact) / Rvalue[i];
    if (std::fabs(double(boundVal) * kBeersTiny) > mipsolver->mipdata_->feastol)
      continue;

    if (Rvalue[i] < 0) {
      bool accept;

      double bound = adjustedUb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], BeersBoundType::kUpper};
    } else {
      bool accept;

      double bound = adjustedLb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], BeersBoundType::kLower};
    }
    if (skipmode == PropRowSkip::kShadow) {
      PropRowSkipShadow& shadow = propRowSkipShadow();
      shadow.tests.fetch_add(1, std::memory_order_relaxed);
      if (wouldskip) {
        shadow.skips.fetch_add(1, std::memory_order_relaxed);
        if (numchgs != numchgsbefore)
          shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
      }
    } else if (infskiptest && infskipmode == PropRowSkip::kShadow) {
      PropRowInfSkipShadow& shadow = propRowInfSkipShadow();
      shadow.tests.fetch_add(1, std::memory_order_relaxed);
      if (wouldskip) {
        shadow.skips.fetch_add(1, std::memory_order_relaxed);
        if (numchgs != numchgsbefore)
          shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
      }
    }
  }

  if (capacity) *capacity = cap;
  return numchgs;
}

// A row whose two sides both propagate is scanned once.  The per-entry code of each side is that of
// propagateRowUpper / propagateRowLower; the sides read the same column
// bounds (deductions are applied after the scan), the capacity threshold is
// the same expression over the same entries in the same order, and the
// lower side's deductions are written behind the upper side's in entry
// order.  The output array, its counts and the threshold are therefore those
// of the two separate calls.  The separate calls remain for the shadow
// instruments (BEERS_PROP_ROW_SKIP_SHADOW, BEERS_PROP_FUSED_CAPACITY_SHADOW),
// which therefore also check this identity.

void BeersDomain::propagateRowBoth(
    const BeersInt* Rindex, const double* Rvalue, BeersInt Rlen, double Rupper,
    const BeersCDouble& minactivity, BeersInt ninfmin, double Rlower,
    const BeersCDouble& maxactivity, BeersInt ninfmax,
    BeersDomainChange* boundchgs, BeersInt& nup, BeersInt& nlo,
    double* capacity) const {
  assert(std::isfinite(double(minactivity)));
  assert(std::isfinite(double(maxactivity)));
  assert(ninfmin <= 1 && ninfmax <= 1);
  const double captol = mipsolver->mipdata_->feastol;
  const double feastol = mipsolver->mipdata_->feastol;
  double cap = -captol;
  assert(propRowSkipMode() == PropRowSkip::kOn);
  const bool skipup = ninfmin == 0;
  const bool skiplo = ninfmax == 0;
  const bool infskipup = ninfmin == 1;
  const bool infskiplo = ninfmax == 1;
  const double upslack = Rupper - double(minactivity);
  const double upmargin =
      kPropRowSkipRel * (std::fabs(Rupper) + std::fabs(double(minactivity)));
  const double loslack = double(maxactivity) - Rlower;
  const double lomargin =
      kPropRowSkipRel * (std::fabs(Rlower) + std::fabs(double(maxactivity)));
  const double skipeps = mipsolver->mipdata_->epsilon;
  BeersDomainChange* lobuf = boundchgs + Rlen;
  BeersInt nu = 0, nl = 0;
  for (BeersInt i = 0; i != Rlen; ++i) {
    const BeersInt col = Rindex[i];
    const double val = Rvalue[i];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (capacity && ub != lb) {
      const double threshold =
          std::fabs(val) *
          boundRange(ub, lb, captol, mipsolver->variableType(col));
      cap = std::max({cap, threshold, captol});
    }
    const bool integral = (skipup || skiplo) && mipsolver->isColIntegral(col);
    // upper side (propagateRowUpper's loop body)
    if (!(skipup && propRowEntryCannotTighten(val, lb, ub, integral, upslack,
                                              upmargin, skipeps))) {
      const BeersCDouble actcontribution = activityContributionMin(val, lb, ub);
      bool take = true;
      BeersCDouble minresact;
      if (ninfmin == 1) {
        if (actcontribution != -kBeersInf ||
            (infskipup && propRowInfEntryCannotTighten(
                              val > 0, Rupper, double(minactivity), val, lb,
                              ub, mipsolver->isColIntegral(col), feastol)))
          take = false;
        else
          minresact = minactivity;
      } else {
        minresact = minactivity - actcontribution;
      }
      if (take) {
        BeersCDouble boundVal = (Rupper - minresact) / val;
        if (!(std::fabs(double(boundVal) * kBeersTiny) > feastol)) {
          bool accept;
          if (val > 0) {
            double bound = adjustedUb(col, boundVal, accept);
            if (accept) boundchgs[nu++] = {bound, col, BeersBoundType::kUpper};
          } else {
            double bound = adjustedLb(col, boundVal, accept);
            if (accept) boundchgs[nu++] = {bound, col, BeersBoundType::kLower};
          }
        }
      }
    }
    // lower side (propagateRowLower's loop body)
    if (!(skiplo && propRowEntryCannotTighten(val, lb, ub, integral, loslack,
                                              lomargin, skipeps))) {
      const BeersCDouble actcontribution = activityContributionMax(val, lb, ub);
      bool take = true;
      BeersCDouble maxresact;
      if (ninfmax == 1) {
        if (actcontribution != kBeersInf ||
            (infskiplo && propRowInfEntryCannotTighten(
                              val < 0, Rlower, double(maxactivity), val, lb,
                              ub, mipsolver->isColIntegral(col), feastol)))
          take = false;
        else
          maxresact = maxactivity;
      } else {
        maxresact = maxactivity - actcontribution;
      }
      if (take) {
        BeersCDouble boundVal = (Rlower - maxresact) / val;
        if (!(std::fabs(double(boundVal) * kBeersTiny) > feastol)) {
          bool accept;
          if (val < 0) {
            double bound = adjustedUb(col, boundVal, accept);
            if (accept) lobuf[nl++] = {bound, col, BeersBoundType::kUpper};
          } else {
            double bound = adjustedLb(col, boundVal, accept);
            if (accept) lobuf[nl++] = {bound, col, BeersBoundType::kLower};
          }
        }
      }
    }
  }
  if (nl > 0 && nu != Rlen) std::copy(lobuf, lobuf + nl, boundchgs + nu);
  nup = nu;
  nlo = nl;
  if (capacity) *capacity = cap;
}

// BEERS_PROP_ROW_ANCHOR_SHADOW: every anchored lookup is compared with a full
// scan of its row (capacity threshold and the single infinite entry of each
// scanned side); counts printed at exit.  The lookup equals the full scan
// only while every bound write since the anchor went through the
// domain-change stack (doChangeBound), which is also what lets an anchor
// survive backtrack() to an empty stack.  Assert-enabled builds always
// check.
namespace {
struct PropRowAnchorShadow {
  bool on = false;
  std::atomic<int64_t> lookups{0}, mismatches{0};
  PropRowAnchorShadow()
      : on(beers::util::beers_env_on("BEERS_PROP_ROW_ANCHOR_SHADOW",
                                            false)) {}
  ~PropRowAnchorShadow() {
    if (!on) return;
    fprintf(stderr,
            "[prop-row-anchor-shadow] lookups %lld mismatches %lld\n",
            (long long)lookups.load(), (long long)mismatches.load());
  }
};
PropRowAnchorShadow& propRowAnchorShadow() {
  static PropRowAnchorShadow shadow;
  return shadow;
}
#ifdef NDEBUG
constexpr bool kAnchorAssert = false;
#else
constexpr bool kAnchorAssert = true;
#endif
}  // namespace

void BeersDomain::anchoredRowShadowCheck(BeersInt row, bool upscan,
                                         bool loscan, double cap,
                                         BeersInt ucol, BeersInt lcol) const {
  const double feastol = mipsolver->mipdata_->feastol;
  const BeersInt start = mipsolver->mipdata_->ARstart_[row];
  const BeersInt end = mipsolver->mipdata_->ARstart_[row + 1];
  double fullcap = -feastol;
  BeersInt nfu = 0, nfl = 0, fu = -1, fl = -1;
  for (BeersInt p = start; p != end; ++p) {
    const BeersInt col = mipsolver->mipdata_->ARindex_[p];
    const double val = mipsolver->mipdata_->ARvalue_[p];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (ub != lb)
      fullcap = std::max(
          {fullcap,
           std::fabs(val) * boundRange(ub, lb, feastol, variableType(col)),
           feastol});
    if (upscan && activityContributionMin(val, lb, ub) == -kBeersInf) {
      ++nfu;
      fu = col;
    }
    if (loscan && activityContributionMax(val, lb, ub) == kBeersInf) {
      ++nfl;
      fl = col;
    }
  }
  const bool same = fullcap == cap && (!upscan || (nfu == 1 && fu == ucol)) &&
                    (!loscan || (nfl == 1 && fl == lcol));
  PropRowAnchorShadow& shadow = propRowAnchorShadow();
  shadow.lookups.fetch_add(1, std::memory_order_relaxed);
  if (!same) shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
  assert(same);
}

// Anchored scans of long model rows: see AnchoredRow in BeersDomain.h.
bool BeersDomain::anchoredRowScan(BeersInt row, bool propRowBoth,
                                  BeersDomainChange* boundchgs,
                                  BeersInt& nup, BeersInt& nlo) {
  const double feastol = mipsolver->mipdata_->feastol;
  const BeersInt minf = activitymininf_[row];
  const BeersInt maxf = activitymaxinf_[row];
  // propagate()'s side conditions; the renormalizations it performs in
  // between do not change the activities' values
  const bool doupper =
      row_upper_[row] != kBeersInf &&
      (maxf != 0 || activitymax_[row] > row_upper_[row] + feastol);
  const bool dolower =
      row_lower_[row] != -kBeersInf &&
      (minf != 0 || activitymin_[row] < row_lower_[row] - feastol);
  if (!doupper && !dolower) return false;
  const bool upscan = doupper && minf <= 1;
  const bool loscan = dolower && maxf <= 1;
  if ((upscan && minf == 0) || (loscan && maxf == 0)) return false;

  if (anchoredRowId_.size() != size_t(mipsolver->numRow())) {
    anchoredRowsClear();
    anchoredRowId_.assign(mipsolver->numRow(), -1);
    const auto& ARstart = mipsolver->mipdata_->ARstart_;
    for (BeersInt i = 0; i != mipsolver->numRow(); ++i)
      if (ARstart[i + 1] - ARstart[i] >= kAnchoredRowMinLen) {
        anchoredRowId_[i] = anchoredRows_.size();
        anchoredRows_.emplace_back();
      }
  }
  if (anchoredRowId_[row] < 0) return false;
  AnchoredRow& a = anchoredRows_[anchoredRowId_[row]];

  double cap;
  BeersInt ucol = -1, lcol = -1;
  double uval = 0.0, lval = 0.0;
  if (!anchoredRowLookup(row, a, upscan, loscan, cap, ucol, uval, lcol,
                         lval)) {
    anchoredRowRebuild(row, a);
    return false;
  }
  // BEERS_PROP_ROW_ANCHOR_SHADOW (and every assert-enabled build): check
  // the lookup against a full scan of the row.
  if (propRowAnchorShadow().on || kAnchorAssert)
    anchoredRowShadowCheck(row, upscan, loscan, cap, ucol, lcol);

  // the renormalizations propagate() performs on this row, in its order
  if (doupper && propRowBoth && minf <= 1) {
    activitymin_[row].renormalize();
    if (!(dolower && maxf <= 1)) activitymin_[row].renormalize();
  } else if (doupper) {
    activitymin_[row].renormalize();
  }
  if (dolower) activitymax_[row].renormalize();

  nup = upscan ? propagateRowUpper(&ucol, &uval, 1, row_upper_[row],
                                   activitymin_[row], minf, boundchgs)
               : 0;
  nlo = loscan ? propagateRowLower(&lcol, &lval, 1, row_lower_[row],
                                   activitymax_[row], maxf, boundchgs + nup)
               : 0;
  capacityThreshold_[row] = cap;
  return true;
}

bool BeersDomain::anchoredRowLookup(BeersInt row, const AnchoredRow& a,
                                    bool upscan, bool loscan, double& cap,
                                    BeersInt& ucol, double& uval,
                                    BeersInt& lcol, double& lval) const {
  const BeersInt T = domchgstack_.size();
  if (a.q < 0 || a.q > T) return false;
  const BeersInt len = mipsolver->mipdata_->ARstart_[row + 1] -
                       mipsolver->mipdata_->ARstart_[row];
  int64_t budget = len / 4;
  const double captol = mipsolver->mipdata_->feastol;
  const BeersLp& model = *mipsolver->model_;
  const BeersInt* Astart = model.a_matrix_.start_.data();
  const BeersInt* Aindex = model.a_matrix_.index_.data();
  const double* Avalue = model.a_matrix_.value_.data();
  cap = a.cap;
  bool mingone[2] = {false, false}, maxgone[2] = {false, false};
  BeersInt nu = 0, nl = 0;
  for (BeersInt k = a.q; k != T; ++k) {
    const BeersDomainChange& c = domchgstack_[k];
    if (c.isRow) continue;
    const BeersInt col = c.column;
    BeersInt p = Astart[col];
    const BeersInt pend = Astart[col + 1];
    budget -= 1 + (pend - p);
    if (budget < 0) return false;
    while (p != pend && Aindex[p] != row) ++p;
    if (p == pend) continue;
    if (col == a.witness) return false;
    const double val = Avalue[p];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (ub != lb)
      cap = std::max({cap,
                      std::fabs(val) * boundRange(ub, lb, captol,
                                                  variableType(col)),
                      captol});
    for (BeersInt b = 0; b != 2; ++b) {
      if (a.infmincol[b] == col) mingone[b] = true;
      if (a.infmaxcol[b] == col) maxgone[b] = true;
    }
    if (upscan && activityContributionMin(val, lb, ub) == -kBeersInf &&
        !(nu > 0 && ucol == col)) {
      ++nu;
      ucol = col;
      uval = val;
    }
    if (loscan && activityContributionMax(val, lb, ub) == kBeersInf &&
        !(nl > 0 && lcol == col)) {
      ++nl;
      lcol = col;
      lval = val;
    }
  }
  if (upscan) {
    if (a.ninfmin > 2) return false;
    for (BeersInt b = 0; b != a.ninfmin; ++b)
      if (!mingone[b]) {
        ++nu;
        ucol = a.infmincol[b];
        uval = a.infminval[b];
      }
    if (nu != 1) return false;
  }
  if (loscan) {
    if (a.ninfmax > 2) return false;
    for (BeersInt b = 0; b != a.ninfmax; ++b)
      if (!maxgone[b]) {
        ++nl;
        lcol = a.infmaxcol[b];
        lval = a.infmaxval[b];
      }
    if (nl != 1) return false;
  }
  return true;
}

void BeersDomain::anchoredRowRebuild(BeersInt row, AnchoredRow& a) {
  const BeersInt T = domchgstack_.size();
  const BeersInt start = mipsolver->mipdata_->ARstart_[row];
  const BeersInt end = mipsolver->mipdata_->ARstart_[row + 1];
  // the anchor sits just below the last branching (a probe's tentative
  // change, a node's branching decision), unless the changes since then
  // exceed what a lookup may walk: then at the current state
  BeersInt q = branchPos_.empty() ? 0 : branchPos_.back();
  if (T - q > (end - start) / 4) q = T;
  // column bounds at stack size q: the bound before the first change of
  // that side in stack[q, T)
  if (anchoredColSlot_.size() != size_t(mipsolver->numCol()))
    anchoredColSlot_.assign(mipsolver->numCol(), -1);
  anchoredOv_.clear();
  for (BeersInt k = q; k != T; ++k) {
    const BeersDomainChange& c = domchgstack_[k];
    if (c.isRow) continue;
    BeersInt& slot = anchoredColSlot_[c.column];
    if (slot < 0) {
      slot = anchoredOv_.size();
      anchoredOv_.push_back({c.column, col_lower_[c.column],
                             col_upper_[c.column], false, false});
    }
    AnchoredOverride& ov = anchoredOv_[slot];
    if (c.boundtype == BeersBoundType::kLower) {
      if (!ov.lbset) {
        ov.lb = prevboundval_[k].first;
        ov.lbset = true;
      }
    } else if (!ov.ubset) {
      ov.ub = prevboundval_[k].first;
      ov.ubset = true;
    }
  }
  const double captol = mipsolver->mipdata_->feastol;
  const BeersInt* ARindex = mipsolver->mipdata_->ARindex_.data();
  const double* ARvalue = mipsolver->mipdata_->ARvalue_.data();
  double cap = -captol;
  BeersInt witness = -1;
  a.ninfmin = 0;
  a.ninfmax = 0;
  for (BeersInt i = start; i != end; ++i) {
    const BeersInt col = ARindex[i];
    const double val = ARvalue[i];
    const BeersInt slot = anchoredColSlot_[col];
    const double lb = slot < 0 ? col_lower_[col] : anchoredOv_[slot].lb;
    const double ub = slot < 0 ? col_upper_[col] : anchoredOv_[slot].ub;
    if (ub != lb) {
      // recomputeCapacityThreshold's step; the witness is the entry that
      // last raised the maximum (the first unfixed entry raises it to at
      // least the floor)
      const double next = std::max(
          {cap, std::fabs(val) * boundRange(ub, lb, captol, variableType(col)),
           captol});
      if (next != cap) witness = col;
      cap = next;
    }
    if (activityContributionMin(val, lb, ub) == -kBeersInf) {
      if (a.ninfmin < 2) {
        a.infmincol[a.ninfmin] = col;
        a.infminval[a.ninfmin] = val;
      }
      a.ninfmin = std::min<BeersInt>(a.ninfmin + 1, 3);
    }
    if (activityContributionMax(val, lb, ub) == kBeersInf) {
      if (a.ninfmax < 2) {
        a.infmaxcol[a.ninfmax] = col;
        a.infmaxval[a.ninfmax] = val;
      }
      a.ninfmax = std::min<BeersInt>(a.ninfmax + 1, 3);
    }
  }
  for (const AnchoredOverride& ov : anchoredOv_) anchoredColSlot_[ov.col] = -1;
  for (BeersInt b = a.ninfmin; b < 2; ++b) a.infmincol[b] = -1;
  for (BeersInt b = a.ninfmax; b < 2; ++b) a.infmaxcol[b] = -1;
  a.q = q;
  a.cap = cap;
  a.witness = witness;
  anchoredMaxQ_ = std::max(anchoredMaxQ_, q);
}

// markPropagate's test for a row whose queue flag is clear.  The activity
// updates check the flag before they ask, so their per-entry loops call this
// directly; it is forced inline there (as a call it was 9-11 % of the probe's
// apply + undo on the OR cells).  The row is queued when either side can
// propagate; both tests only read the row's state, so evaluating the side the
// update moved first (kMinActivityMoved: the upper side, which reads the
// minimal activity, else the lower side) and stopping at the first true one
// gives the same answer and the same queue.
template <bool kMinActivityMoved>
BEERS_DOMAIN_FORCE_INLINE void BeersDomain::markPropagateUnqueued(
    BeersInt row) {
  // Use node-local row bounds (equal to the model bounds unless row-active
  // branching tightened this row) so a tightened row keeps re-propagating.
  const double rowlower = row_lower_[row];
  const double rowupper = row_upper_[row];
  auto proplower = [&]() {
    return rowlower != -kBeersInf &&
           (activitymininf_[row] != 0 ||
            activitymin_[row] < rowlower - mipsolver->mipdata_->feastol) &&
           (activitymaxinf_[row] == 1 ||
            (double(activitymax_[row]) - rowlower) <= capacityThreshold_[row]);
  };
  auto propupper = [&]() {
    return rowupper != kBeersInf &&
           (activitymaxinf_[row] != 0 ||
            activitymax_[row] > rowupper + mipsolver->mipdata_->feastol) &&
           (activitymininf_[row] == 1 ||
            (rowupper - double(activitymin_[row])) <= capacityThreshold_[row]);
  };

  if (kMinActivityMoved ? (propupper() || proplower())
                        : (proplower() || propupper())) {
    propagateinds_.push_back(row);
    propagateflags_[row] = 1;
  }
}

void BeersDomain::updateThresholdLbChange(BeersInt col, double newbound,
                                          double val, double& threshold) const {
  if (newbound != col_upper_[col]) {
    double thresholdNew =
        std::fabs(val) * boundRange(col_upper_[col], newbound,
                                    mipsolver->mipdata_->feastol,
                                    variableType(col));

    // the new threshold is now the maximum of the new threshold and the current
    // one
    threshold =
        std::max({threshold, thresholdNew, mipsolver->mipdata_->feastol});
  }
}

void BeersDomain::updateThresholdUbChange(BeersInt col, double newbound,
                                          double val, double& threshold) const {
  if (newbound != col_lower_[col]) {
    double thresholdNew =
        std::fabs(val) * boundRange(newbound, col_lower_[col],
                                    mipsolver->mipdata_->feastol,
                                    variableType(col));

    // the new threshold is now the maximum of the new threshold and the current
    // one
    threshold =
        std::max({threshold, thresholdNew, mipsolver->mipdata_->feastol});
  }
}

void BeersDomain::updateActivityLbChange(BeersInt col, double oldbound,
                                         double newbound) {
  auto mip = mipsolver->model_;
  BeersInt start = mip->a_matrix_.start_[col];
  BeersInt end = mip->a_matrix_.start_[col + 1];
  prop_work_ += end - start;

  assert(!infeasible_);

  if (objProp_.isActive() && objProp_.hasCost(col)) {
    objProp_.updateActivityLbChange(col, oldbound, newbound);
    if (infeasible_) return;
  }

  const BoundMoveDelta movedelta(oldbound, newbound, -kBeersInf);
  // updateThresholdLbChange's entry-independent part, evaluated once, on
  // the first entry that needs it: a tightening moves no threshold.
  const bool thr_on = newbound != col_upper_[col];
  double thr_range = 0.0;
  bool thr_ready = false;
  const double thr_feastol = mipsolver->mipdata_->feastol;
  auto movethreshold = [&](double val, double& threshold) {
    if (thr_on) {
      if (!thr_ready) {
        thr_range = boundRange(col_upper_[col], newbound, thr_feastol,
                               variableType(col));
        thr_ready = true;
      }
      threshold = std::max({threshold, std::fabs(val) * thr_range, thr_feastol});
    }
  };

  for (BeersInt i = start; i != end; ++i) {
    if (mip->a_matrix_.value_[i] > 0) {
      // INFINITY-REMOVAL MARK.  computeDelta expresses a bound move off
      // +-inf as `newbound * val`, i.e. RELATIVE TO THE FINITE PART only: the
      // activity genuinely improved from an infinite contribution to a finite
      // one, but a delta cannot express that and routinely comes out 0 or with
      // the "relaxing" sign.  The delta-sign guard below then takes its
      // `continue` and skips markPropagate on exactly the event that ENABLES
      // propagateRowUpper/Lower -- both require ninf <= 1, so dropping an
      // infinite contributor is precisely when a previously un-propagatable
      // row becomes propagatable.  Removing an infinity is ALWAYS a tightening
      // (min activity rises off -inf / max activity falls off +inf), so
      // snapshot the counter and let the guard see it.
      //
      // Marking a row is a SCHEDULING hint only: propagateRow* re-derives
      // every bound from the exact current activities, so this widens WHEN a
      // row is examined, never WHAT may be deduced.
      //
      // Found on mushroom-best, whose KKT stationarity chain runs through the
      // free equality-row duals: without this, forcing even all 8466 dual
      // literals produced zero deductions.  (docs: reported in the
      // mushroom-best FBBT investigation, 2026-09-03.)
      const BeersInt ninf_before_a = activitymininf_[mip->a_matrix_.index_[i]];
      BeersCDouble deltamin = movedelta(
          mip->a_matrix_.value_[i], activitymininf_[mip->a_matrix_.index_[i]]);
      activitymin_[mip->a_matrix_.index_[i]] += deltamin;

#ifndef NDEBUG
      {
        BeersInt tmpinf;
        BeersCDouble tmpminact;
        computeMinActivity(
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]],
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1],
            mipsolver->mipdata_->ARindex_.data(),
            mipsolver->mipdata_->ARvalue_.data(), tmpinf, tmpminact);
        assert(debugActivitiesAgree(activitymin_[mip->a_matrix_.index_[i]],
                                    tmpminact,
                                    mipsolver->mipdata_->feastol));
        assert(tmpinf == activitymininf_[mip->a_matrix_.index_[i]]);
      }
#endif

      if (recordRedundantRows_ &&
          mip->row_lower_[mip->a_matrix_.index_[i]] != -kBeersInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] == kBeersInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamin <= 0 &&
          activitymininf_[mip->a_matrix_.index_[i]] >= ninf_before_a) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (mip->row_upper_[mip->a_matrix_.index_[i]] != kBeersInf &&
          activitymininf_[mip->a_matrix_.index_[i]] == 0 &&
          activitymin_[mip->a_matrix_.index_[i]] -
                  mip->row_upper_[mip->a_matrix_.index_[i]] >
              mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowUpper(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymininf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          mip->row_upper_[mip->a_matrix_.index_[i]] != kBeersInf)
        markPropagateUnqueued<true>(mip->a_matrix_.index_[i]);
    } else {
      // Infinity-removal mark: see updateActivityLbChange's first branch.
      const BeersInt ninf_before_b = activitymaxinf_[mip->a_matrix_.index_[i]];
      BeersCDouble deltamax = movedelta(
          mip->a_matrix_.value_[i], activitymaxinf_[mip->a_matrix_.index_[i]]);
      activitymax_[mip->a_matrix_.index_[i]] += deltamax;

#ifndef NDEBUG
      {
        BeersInt tmpinf;
        BeersCDouble tmpmaxact;
        computeMaxActivity(
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]],
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1],
            mipsolver->mipdata_->ARindex_.data(),
            mipsolver->mipdata_->ARvalue_.data(), tmpinf, tmpmaxact);
        assert(debugActivitiesAgree(activitymax_[mip->a_matrix_.index_[i]],
                                    tmpmaxact,
                                    mipsolver->mipdata_->feastol));
        assert(tmpinf == activitymaxinf_[mip->a_matrix_.index_[i]]);
      }
#endif

      if (recordRedundantRows_ &&
          mip->row_lower_[mip->a_matrix_.index_[i]] == -kBeersInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] != kBeersInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamax >= 0 &&
          activitymaxinf_[mip->a_matrix_.index_[i]] >= ninf_before_b) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (mip->row_lower_[mip->a_matrix_.index_[i]] != -kBeersInf &&
          activitymaxinf_[mip->a_matrix_.index_[i]] == 0 &&
          mip->row_lower_[mip->a_matrix_.index_[i]] -
                  activitymax_[mip->a_matrix_.index_[i]] >
              mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowLower(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymaxinf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          mip->row_lower_[mip->a_matrix_.index_[i]] != -kBeersInf)
        markPropagateUnqueued<false>(mip->a_matrix_.index_[i]);
    }
  }

  if (infeasible_) {
    assert(infeasible_reason.type == Reason::kModelRowLower ||
           infeasible_reason.type == Reason::kModelRowUpper);
    assert(infeasible_reason.index == mip->a_matrix_.index_[end - 1]);
  } else {
    // Explanation: If cutpoolpropagation[i] returns infeasible,
    // we still need to update the domain threshold values using
    // cutpoolpropagation[j], j > i, and reverse the activity
    // changes made by cutpoolpropagation[j] j < i.
    BeersInt infeascutpool = -1;
    const BeersInt ncutpoolprop =
        static_cast<BeersInt>(cutpoolpropagation.size());
    for (BeersInt i = 0; i != ncutpoolprop; ++i) {
      if (!infeasible_) {
        cutpoolpropagation[i].updateActivityLbChange(col, oldbound, newbound,
                                                     true, true, infeasible_);
        if (infeasible_) infeascutpool = i;
      } else {
        cutpoolpropagation[i].updateActivityLbChange(col, oldbound, newbound,
                                                     true, false, infeasible_);
      }
    }
    for (BeersInt i = 0; i < infeascutpool; ++i) {
      cutpoolpropagation[i].updateActivityLbChange(col, oldbound, newbound,
                                                   false, true, infeasible_);
    }
  }

  if (infeasible_) {
    std::swap(oldbound, newbound);
    for (BeersInt i = start; i != end; ++i) {
      if (mip->a_matrix_.value_[i] > 0) {
        activitymin_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         -kBeersInf, activitymininf_[mip->a_matrix_.index_[i]]);
      } else {
        activitymax_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         -kBeersInf, activitymaxinf_[mip->a_matrix_.index_[i]]);
      }
    }

    if (objProp_.isActive() && objProp_.hasCost(col)) {
      objProp_.updateActivityLbChange(col, oldbound, newbound);
    }

    return;
  } else {
    for (ConflictPoolPropagation& conflictprop : conflictPoolPropagation)
      conflictprop.updateActivityLbChange(col, oldbound, newbound);
  }
}

void BeersDomain::updateActivityUbChange(BeersInt col, double oldbound,
                                         double newbound) {
  auto mip = mipsolver->model_;
  BeersInt start = mip->a_matrix_.start_[col];
  BeersInt end = mip->a_matrix_.start_[col + 1];
  prop_work_ += end - start;

  assert(!infeasible_);

  if (objProp_.isActive() && objProp_.hasCost(col)) {
    objProp_.updateActivityUbChange(col, oldbound, newbound);
    if (infeasible_) return;
  }

  const BoundMoveDelta movedelta(oldbound, newbound, kBeersInf);
  // updateThresholdUbChange's entry-independent part, evaluated once, on
  // the first entry that needs it: a tightening moves no threshold.
  const bool thr_on = newbound != col_lower_[col];
  double thr_range = 0.0;
  bool thr_ready = false;
  const double thr_feastol = mipsolver->mipdata_->feastol;
  auto movethreshold = [&](double val, double& threshold) {
    if (thr_on) {
      if (!thr_ready) {
        thr_range = boundRange(newbound, col_lower_[col], thr_feastol,
                               variableType(col));
        thr_ready = true;
      }
      threshold = std::max({threshold, std::fabs(val) * thr_range, thr_feastol});
    }
  };

  for (BeersInt i = start; i != end; ++i) {
    if (mip->a_matrix_.value_[i] > 0) {
      // Infinity-removal mark: see updateActivityLbChange's first branch.
      const BeersInt ninf_before_c = activitymaxinf_[mip->a_matrix_.index_[i]];
      BeersCDouble deltamax = movedelta(
          mip->a_matrix_.value_[i], activitymaxinf_[mip->a_matrix_.index_[i]]);
      activitymax_[mip->a_matrix_.index_[i]] += deltamax;

#ifndef NDEBUG
      {
        BeersInt tmpinf;
        BeersCDouble tmpmaxact;
        computeMaxActivity(
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]],
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1],
            mipsolver->mipdata_->ARindex_.data(),
            mipsolver->mipdata_->ARvalue_.data(), tmpinf, tmpmaxact);
        assert(debugActivitiesAgree(activitymax_[mip->a_matrix_.index_[i]],
                                    tmpmaxact,
                                    mipsolver->mipdata_->feastol));
        assert(tmpinf == activitymaxinf_[mip->a_matrix_.index_[i]]);
      }
#endif

      if (recordRedundantRows_ &&
          mip->row_lower_[mip->a_matrix_.index_[i]] == -kBeersInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] != kBeersInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamax >= 0 &&
          activitymaxinf_[mip->a_matrix_.index_[i]] >= ninf_before_c) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (mip->row_lower_[mip->a_matrix_.index_[i]] != -kBeersInf &&
          activitymaxinf_[mip->a_matrix_.index_[i]] == 0 &&
          mip->row_lower_[mip->a_matrix_.index_[i]] -
                  activitymax_[mip->a_matrix_.index_[i]] >
              mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowLower(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymaxinf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          mip->row_lower_[mip->a_matrix_.index_[i]] != -kBeersInf) {
        markPropagateUnqueued<false>(mip->a_matrix_.index_[i]);
      }
    } else {
      // Infinity-removal mark: see updateActivityLbChange's first branch.
      const BeersInt ninf_before_d = activitymininf_[mip->a_matrix_.index_[i]];
      BeersCDouble deltamin = movedelta(
          mip->a_matrix_.value_[i], activitymininf_[mip->a_matrix_.index_[i]]);
      activitymin_[mip->a_matrix_.index_[i]] += deltamin;

#ifndef NDEBUG
      {
        BeersInt tmpinf;
        BeersCDouble tmpminact;
        computeMinActivity(
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]],
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1],
            mipsolver->mipdata_->ARindex_.data(),
            mipsolver->mipdata_->ARvalue_.data(), tmpinf, tmpminact);
        assert(debugActivitiesAgree(activitymin_[mip->a_matrix_.index_[i]],
                                    tmpminact,
                                    mipsolver->mipdata_->feastol));
        assert(tmpinf == activitymininf_[mip->a_matrix_.index_[i]]);
      }
#endif

      if (recordRedundantRows_ &&
          mip->row_lower_[mip->a_matrix_.index_[i]] != -kBeersInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] == kBeersInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamin <= 0 &&
          activitymininf_[mip->a_matrix_.index_[i]] >= ninf_before_d) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (mip->row_upper_[mip->a_matrix_.index_[i]] != kBeersInf &&
          activitymininf_[mip->a_matrix_.index_[i]] == 0 &&
          activitymin_[mip->a_matrix_.index_[i]] -
                  mip->row_upper_[mip->a_matrix_.index_[i]] >
              mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowUpper(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymininf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          mip->row_upper_[mip->a_matrix_.index_[i]] != kBeersInf) {
        markPropagateUnqueued<true>(mip->a_matrix_.index_[i]);
      }
    }
  }

  if (infeasible_) {
    assert(infeasible_reason.type == Reason::kModelRowLower ||
           infeasible_reason.type == Reason::kModelRowUpper);
    assert(infeasible_reason.index == mip->a_matrix_.index_[end - 1]);
  } else {
    // Explanation: If cutpoolpropagation[i] returns infeasible,
    // we still need to update the domain threshold values using
    // cutpoolpropagation[j], j > i, and reverse the activity
    // changes made by cutpoolpropagation[j] j < i.
    BeersInt infeascutpool = -1;
    const BeersInt ncutpoolprop =
        static_cast<BeersInt>(cutpoolpropagation.size());
    for (BeersInt i = 0; i != ncutpoolprop; ++i) {
      if (!infeasible_) {
        cutpoolpropagation[i].updateActivityUbChange(col, oldbound, newbound,
                                                     true, true, infeasible_);
        if (infeasible_) infeascutpool = i;
      } else {
        cutpoolpropagation[i].updateActivityUbChange(col, oldbound, newbound,
                                                     true, false, infeasible_);
      }
    }
    for (BeersInt i = 0; i < infeascutpool; ++i) {
      cutpoolpropagation[i].updateActivityUbChange(col, oldbound, newbound,
                                                   false, true, infeasible_);
    }
  }

  if (infeasible_) {
    std::swap(oldbound, newbound);
    for (BeersInt i = start; i != end; ++i) {
      if (mip->a_matrix_.value_[i] > 0) {
        activitymax_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         kBeersInf, activitymaxinf_[mip->a_matrix_.index_[i]]);
      } else {
        activitymin_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         kBeersInf, activitymininf_[mip->a_matrix_.index_[i]]);
      }
    }

    if (objProp_.isActive() && objProp_.hasCost(col)) {
      objProp_.updateActivityUbChange(col, oldbound, newbound);
    }

    return;
  } else {
    for (ConflictPoolPropagation& conflictprop : conflictPoolPropagation)
      conflictprop.updateActivityUbChange(col, oldbound, newbound);
  }
}

bool BeersDomain::upperBoundChangeInfeasible(BeersInt col,
                                             double newub) const {
  const BeersLp& mip = *mipsolver->model_;
  const double oldub = col_upper_[col];
  if (newub >= oldub) return false;
  const double feastol = mipsolver->mipdata_->feastol;
  for (BeersInt i = mip.a_matrix_.start_[col];
       i != mip.a_matrix_.start_[col + 1]; ++i) {
    const BeersInt row = mip.a_matrix_.index_[i];
    const double val = mip.a_matrix_.value_[i];
    if (val > 0) {
      if (mip.row_lower_[row] == -kBeersInf) continue;
      BeersInt ninf = activitymaxinf_[row];
      const BeersCDouble act =
          activitymax_[row] + computeDelta(val, oldub, newub, kBeersInf, ninf);
      if (ninf == 0 && mip.row_lower_[row] - act > feastol) return true;
    } else {
      if (mip.row_upper_[row] == kBeersInf) continue;
      BeersInt ninf = activitymininf_[row];
      const BeersCDouble act =
          activitymin_[row] + computeDelta(val, oldub, newub, kBeersInf, ninf);
      if (ninf == 0 && act - mip.row_upper_[row] > feastol) return true;
    }
  }
  return false;
}

void BeersDomain::recomputeCapacityThreshold(BeersInt row) {
  BeersInt start = mipsolver->mipdata_->ARstart_[row];
  BeersInt end = mipsolver->mipdata_->ARstart_[row + 1];

  capacityThreshold_[row] = -feastol();
  for (BeersInt i = start; i < end; ++i) {
    BeersInt col = mipsolver->mipdata_->ARindex_[i];

    if (col_upper_[col] == col_lower_[col]) continue;

    double threshold = std::fabs(mipsolver->mipdata_->ARvalue_[i]) *
                       boundRange(col_upper_[col], col_lower_[col], feastol(),
                                  variableType(col));

    capacityThreshold_[row] =
        std::max({capacityThreshold_[row], threshold, feastol()});
  }
}

void BeersDomain::updateRedundantRows(BeersInt row) {
  if (!isRedundantRow(row)) {
    // row that was found to be redundant should not be non-redundant
    assert(redundantRows_.find(row) == nullptr);
    return;
  }
  // row is redundant
  redundantRows_.insert(row);
}

double BeersDomain::getRedundantRowValue(BeersInt row) const {
  if (mipsolver->rowLower(row) != -kBeersInf) {
    assert(mipsolver->rowUpper(row) == kBeersInf);
    return static_cast<double>(activitymin_[row] - mipsolver->rowLower(row));
  } else {
    assert(mipsolver->rowUpper(row) != kBeersInf);
    return static_cast<double>(activitymax_[row] - mipsolver->rowUpper(row));
  }
}

bool BeersDomain::isRedundantRow(BeersInt row) const {
  return (getMinActivity(row) >= mipsolver->rowLower(row) - feastol() &&
          getMaxActivity(row) <= mipsolver->rowUpper(row) + feastol());
}

void BeersDomain::markPropagateCut(Reason reason) {
  switch (reason.type) {
    case Reason::kUnknown:
    case Reason::kCliqueTable:
    case Reason::kBranching:
    case Reason::kModelRowLower:
    case Reason::kModelRowUpper:
    case Reason::kConflictingBounds:
    case Reason::kObjective:
      break;
    default:
      assert(reason.type >= 0 &&
             reason.type < BeersInt(cutpoolpropagation.size() +
                                    conflictPoolPropagation.size()));
      if (reason.type < (BeersInt)cutpoolpropagation.size())
        cutpoolpropagation[reason.type].markPropagateCut(reason.index);
      else
        conflictPoolPropagation[reason.type - cutpoolpropagation.size()]
            .markPropagateConflict(reason.index);
  }
}

void BeersDomain::markPropagate(BeersInt row) {
  if (!propagateflags_[row]) markPropagateUnqueued<false>(row);
}

void BeersDomain::computeRowActivities() {
  // Re-seed the five row-indexed vectors below from the model, not just resize
  // them.  This is upstream's de-facto "the model changed" hook, and the fork
  // added row-indexed state to the domain that it did not cover:
  //
  //   * row_lower_/row_upper_ were snapshotted ONCE in the constructor.
  //     runSetup rounds integral rows' bounds AFTER that snapshot
  //     (ceil/floor at BeersMipSolverData.cpp), so the domain kept the looser
  //     un-rounded values and propagated with them, feeding stale bounds into
  //     the node LP via BeersLpRelaxation::resetToGlobalDomain.
  //     REACHABLE ON THE PRESOLVE-OFF PATH ONLY.  With presolve on, HPresolve
  //     rounds integral rows' sides itself during implied-integrality
  //     detection and setupDomainPropagation rebuilds the domain from that
  //     model, so runSetup's rounding finds nothing left to round.  Measured:
  //     over 23 curated bilevel instances and 4 vanilla MIPs, 63 calls, ZERO
  //     with any differing row bound; the synthetic fractional-RHS MIP differs
  //     on 5/5 rows only under --presolve off.
  //   * rowLowerPos_/rowUpperPos_/changedrowsflags_ were only sized in the
  //     constructor, so if numRow grew between the last full domain rebuild
  //     and here, propagate() read row_upper_[i] past the end.
  //
  // Safe to re-seed here: both callers (runSetup and setupDomainPropagation)
  // run on the GLOBAL domain during setup, never on a node-local domain that
  // has row-active complementarity pins on its stack -- which is the only
  // thing that ever makes these differ from the model.  Measured over the same
  // 63 calls: domchgstack_, changedrows_ and changedcols_ were empty at EVERY
  // one, so resetting rowLowerPos_/changedrows_ cannot orphan a live stack
  // entry.
  //
  // NOT covered here, deliberately: propagateflags_ is resized (old values
  // retained) and propagateinds_ is only reserved, never cleared -- see the
  // resize block below.  They are row-indexed too, and they are the pair
  // propagate() dereferences, so if numRow ever DID change across this call a
  // stale propagateinds_ entry would index propagateflags_ out of range.  Not
  // reproducible today (sizes matched numCol/numRow at all 63 calls); left
  // alone rather than changing propagation state on an unmeasured path.
  row_lower_ = mipsolver->model_->row_lower_;
  row_upper_ = mipsolver->model_->row_upper_;
  anchoredRowsClear();
  rowLowerPos_.assign(mipsolver->numRow(), -1);
  rowUpperPos_.assign(mipsolver->numRow(), -1);
  changedrowsflags_.assign(mipsolver->numRow(), 0);
  changedrows_.clear();
  changedrows_.reserve(mipsolver->numRow());

  activitymin_.resize(mipsolver->numRow());
  activitymininf_.resize(mipsolver->numRow());
  activitymax_.resize(mipsolver->numRow());
  activitymaxinf_.resize(mipsolver->numRow());
  capacityThreshold_.resize(mipsolver->numRow());
  propagateflags_.resize(mipsolver->numRow());
  propagateinds_.reserve(mipsolver->numRow());

  for (BeersInt i = 0; i != mipsolver->numRow(); ++i) {
    BeersInt start = mipsolver->mipdata_->ARstart_[i];
    BeersInt end = mipsolver->mipdata_->ARstart_[i + 1];

    computeMinActivity(start, end, mipsolver->mipdata_->ARindex_.data(),
                       mipsolver->mipdata_->ARvalue_.data(), activitymininf_[i],
                       activitymin_[i]);
    computeMaxActivity(start, end, mipsolver->mipdata_->ARindex_.data(),
                       mipsolver->mipdata_->ARvalue_.data(), activitymaxinf_[i],
                       activitymax_[i]);

    recomputeCapacityThreshold(i);

    if ((activitymininf_[i] <= 1 && mipsolver->rowUpper(i) != kBeersInf) ||
        (activitymaxinf_[i] <= 1 && mipsolver->rowLower(i) != -kBeersInf)) {
      markPropagate(i);
      // propagateflags_[i] = 1;
      // propagateinds_.push_back(i);
    }
  }
}

double BeersDomain::doChangeBound(const BeersDomainChange& boundchg,
                                  bool complmarks) {
  if (boundchg.isRow) return doChangeRowBound(boundchg, complmarks);

  double oldbound;

  if (boundchg.boundtype == BeersBoundType::kLower) {
    oldbound = col_lower_[boundchg.column];
    col_lower_[boundchg.column] = boundchg.boundval;
    if (oldbound != boundchg.boundval) {
      if (!infeasible_)
        updateActivityLbChange(boundchg.column, oldbound, boundchg.boundval);

      if (!isChangedCol(boundchg.column)) {
        changedcolsflags_[boundchg.column] = 1;
        changedcols_.push_back(boundchg.column);
      }
    }
  } else {
    oldbound = col_upper_[boundchg.column];
    col_upper_[boundchg.column] = boundchg.boundval;
    if (oldbound != boundchg.boundval) {
      if (!infeasible_)
        updateActivityUbChange(boundchg.column, oldbound, boundchg.boundval);

      if (!isChangedCol(boundchg.column)) {
        changedcolsflags_[boundchg.column] = 1;
        changedcols_.push_back(boundchg.column);
      }
    }
  }

  // Complementarity dirty-set: this is the single writer of col_lower_/
  // col_upper_, so marking here covers propagation tightenings, branching,
  // implications AND backtrack restorations (a restored bound can re-arm a
  // pair rule, e.g. col_upper_[lam] popping back above 0 while the s side
  // stays tight).  Unconditional on infeasible_: bounds changed either way.
  if (complmarks && oldbound != boundchg.boundval) {
    complMarkColDirty(boundchg.column);
    complMarkRowPairsForCol(boundchg.column);
  }

  return oldbound;
}

void BeersDomain::changeRowBound(BeersDomainChange boundchg, Reason reason) {
  // Row-active branching: tighten a node-local row bound (boundchg.column is a
  // row index).  Mirrors the column path but on row_lower_/row_upper_, without
  // the column-only clique/binary/debug machinery.
  const BeersInt row = boundchg.column;
  assert(row >= 0 && row < (BeersInt)row_upper_.size());

  BeersInt prevPos;
  if (boundchg.boundtype == BeersBoundType::kLower) {
    if (boundchg.boundval <= row_lower_[row]) {
      if (reason.type != Reason::kBranching) return;
      boundchg.boundval = row_lower_[row];
    }
    if (boundchg.boundval > row_upper_[row]) {
      if (boundchg.boundval - row_upper_[row] > mipsolver->mipdata_->feastol) {
        if (!infeasible_) {
          infeasible_pos = domchgstack_.size();
          infeasible_ = true;
          infeasible_reason = Reason::conflictingBounds(domchgstack_.size());
        }
      } else {
        boundchg.boundval = row_upper_[row];
        if (boundchg.boundval == row_lower_[row]) return;
      }
    }
    prevPos = rowLowerPos_[row];
    rowLowerPos_[row] = domchgstack_.size();
  } else {
    if (boundchg.boundval >= row_upper_[row]) {
      if (reason.type != Reason::kBranching) return;
      boundchg.boundval = row_upper_[row];
    }
    if (boundchg.boundval < row_lower_[row]) {
      if (row_lower_[row] - boundchg.boundval > mipsolver->mipdata_->feastol) {
        if (!infeasible_) {
          infeasible_pos = domchgstack_.size();
          infeasible_ = true;
          infeasible_reason = Reason::conflictingBounds(domchgstack_.size());
        }
      } else {
        boundchg.boundval = row_lower_[row];
        if (boundchg.boundval == row_upper_[row]) return;
      }
    }
    prevPos = rowUpperPos_[row];
    rowUpperPos_[row] = domchgstack_.size();
  }

  if (reason.type == Reason::kBranching)
    branchPos_.push_back(domchgstack_.size());

  assert(prevPos < (BeersInt)domchgstack_.size());

  // Mirror the column path (see changeBound below): the debug solution has to
  // be told about row-typed changes too.  changeBound delegates here and
  // returns, so without this call NO row change was ever reported -- the
  // instrument could evaluate them (BeersDebugSol::rowActivity) but was never
  // handed one.  A row-active complementarity pin that legitimately excludes
  // the debug solution therefore left conflictingBounds empty, and the next
  // ordinary deduction inside that node was blamed for the exclusion.
  mipsolver->mipdata_->debugSolution.boundChangeAdded(
      *this, boundchg, reason.type == Reason::kBranching);

  double oldbound = doChangeBound(boundchg);

  pushDomchgFlags(prevPos, reason.type == Reason::kBranching);
  prevboundval_.emplace_back(oldbound, prevPos);
  domchgstack_.push_back(boundchg);
  domchgreason_.push_back(reason);
}

void BeersDomain::changeBound(BeersDomainChange boundchg, Reason reason) {
  if (tl_probe_side_thread && this == &mipsolver->mipdata_->getDomain())
    probeSideThreadHit("global domain bound change");
  if (boundchg.isRow) {
    changeRowBound(boundchg, reason);
    return;
  }
  assert(boundchg.column >= 0);
  assert(boundchg.column < (BeersInt)col_upper_.size());
  // assert(infeasible_ == 0);
  // if (reason.type == Reason::kObjective) {
  //   if (!mipsolver->submip)
  //     printf("objective propagator changed %s bound of column %d to %g\n",
  //            boundchg.boundtype == BeersBoundType::kLower ? "lower" :
  //            "upper", boundchg.column, boundchg.boundval);
  // }

  BeersInt prevPos;
  if (boundchg.boundtype == BeersBoundType::kLower) {
    if (mipsolver->isColIntegral(boundchg.column)) {
      boundchg.boundval = std::ceil(boundchg.boundval - feastol());
    }
    if (boundchg.boundval <= col_lower_[boundchg.column]) {
      if (reason.type != Reason::kBranching) return;
      boundchg.boundval = col_lower_[boundchg.column];
    }
    if (boundchg.boundval > col_upper_[boundchg.column]) {
      if (boundchg.boundval - col_upper_[boundchg.column] >
          mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        if (!infeasible_) {
          infeasible_pos = domchgstack_.size();
          infeasible_ = true;
          infeasible_reason = Reason::conflictingBounds(domchgstack_.size());
        }
      } else {
        boundchg.boundval = col_upper_[boundchg.column];
        if (boundchg.boundval == col_lower_[boundchg.column]) return;
      }
    }

    prevPos = colLowerPos_[boundchg.column];
    colLowerPos_[boundchg.column] = domchgstack_.size();
  } else {
    if (mipsolver->isColIntegral(boundchg.column)) {
      boundchg.boundval = std::floor(boundchg.boundval + feastol());
    }
    if (boundchg.boundval >= col_upper_[boundchg.column]) {
      if (reason.type != Reason::kBranching) return;
      boundchg.boundval = col_upper_[boundchg.column];
    }
    if (boundchg.boundval < col_lower_[boundchg.column]) {
      if (col_lower_[boundchg.column] - boundchg.boundval >
          mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        if (!infeasible_) {
          infeasible_pos = domchgstack_.size();
          infeasible_ = true;
          infeasible_reason = Reason::conflictingBounds(domchgstack_.size());
        }
      } else {
        boundchg.boundval = col_lower_[boundchg.column];
        if (boundchg.boundval == col_upper_[boundchg.column]) return;
      }
    }

    prevPos = colUpperPos_[boundchg.column];
    colUpperPos_[boundchg.column] = domchgstack_.size();
  }

  mipsolver->mipdata_->debugSolution.boundChangeAdded(
      *this, boundchg, reason.type == Reason::kBranching);

  if (reason.type == Reason::kBranching)
    branchPos_.push_back(domchgstack_.size());

  assert(prevPos < (BeersInt)domchgstack_.size());

  bool binary = isBinary(boundchg.column);

  double oldbound = doChangeBound(boundchg);

  pushDomchgFlags(prevPos, reason.type == Reason::kBranching);
  prevboundval_.emplace_back(oldbound, prevPos);
  domchgstack_.push_back(boundchg);
  domchgreason_.push_back(reason);

  if (binary && !infeasible_ && isFixed(boundchg.column)) {
    mipsolver->mipdata_->cliquetable.addImplications(
        *this, boundchg.column, col_lower_[boundchg.column] > 0.5);
    if (!infeasible_) {
      mipsolver->mipdata_->implications.applyImplications(
          *this, boundchg.column, col_lower_[boundchg.column] > 0.5);
    }
  }
}

bool BeersDomain::checkChangeBound(BeersBoundType boundtype, BeersInt col,
                                   BeersCDouble boundval, Reason reason) {
  if (std::abs(static_cast<double>(boundval * kBeersTiny)) > feastol())
    return false;
  bool accept;
  double bound = boundtype == BeersBoundType::kLower
                     ? adjustedLb(col, boundval, accept)
                     : adjustedUb(col, boundval, accept);
  if (!accept) return false;
  changeBound(boundtype, col, bound, reason);
  return true;
}

void BeersDomain::setDomainChangeStack(
    const std::vector<BeersDomainChange>& domchgstack) {
  infeasible_ = false;
  mipsolver->mipdata_->debugSolution.resetDomain(*this);

  if (!domchgstack_.empty())
    for (const BeersDomainChange& domchg : domchgstack_) posSlot(domchg) = -1;

  prevboundval_.clear();
  domchgstack_.clear();
  stackFloor_ = 0;
  stackWatchPos_ = -1;
  complMarksLivePos_ = 0;
  anchoredRowsInvalidate();
  domchgreason_.clear();
  domchgflags_.clear();
  branchPos_.clear();
  BeersInt stacksize = domchgstack.size();
  for (BeersInt k = 0; k != stacksize; ++k) {
    if (domchgstack[k].boundtype == BeersBoundType::kLower &&
        domchgstack[k].boundval <= curLower(domchgstack[k]))
      continue;
    if (domchgstack[k].boundtype == BeersBoundType::kUpper &&
        domchgstack[k].boundval >= curUpper(domchgstack[k]))
      continue;

    changeBound(domchgstack[k], Reason::unspecified());

    if (infeasible_) break;
  }
}

void BeersDomain::setDomainChangeStack(
    const std::vector<BeersDomainChange>& domchgstack,
    const std::vector<BeersInt>& branchingPositions) {
  infeasible_ = false;
  mipsolver->mipdata_->debugSolution.resetDomain(*this);

  if (!domchgstack_.empty())
    for (const BeersDomainChange& domchg : domchgstack_) posSlot(domchg) = -1;

  prevboundval_.clear();
  domchgstack_.clear();
  stackFloor_ = 0;
  stackWatchPos_ = -1;
  complMarksLivePos_ = 0;
  anchoredRowsInvalidate();
  domchgreason_.clear();
  domchgflags_.clear();
  branchPos_.clear();
  BeersInt stacksize = domchgstack.size();
  BeersInt k = 0;
  for (BeersInt branchPos : branchingPositions) {
    for (; k < branchPos; ++k) {
      if (domchgstack[k].boundtype == BeersBoundType::kLower &&
          domchgstack[k].boundval <= curLower(domchgstack[k]))
        continue;
      if (domchgstack[k].boundtype == BeersBoundType::kUpper &&
          domchgstack[k].boundval >= curUpper(domchgstack[k]))
        continue;

      changeBound(domchgstack[k], Reason::unspecified());
      if (!infeasible_) propagate();
      if (infeasible_) return;
    }

    if (k == stacksize) return;

    // For redundant branching bound changes we need to be more careful due to
    // symmetry handling. If these bound changes are redundant simply because
    // the corresponding subtree was enumerated and hence the global bound
    // updated, then we still need to keep their status as branching variables
    // for computing correct stabilizers. They can, however, be safely dropped
    // if they are either strictly redundant in the global domain, or if there
    // is already a local bound change that makes the branching change
    // redundant.
    if (domchgstack[k].boundtype == BeersBoundType::kLower) {
      if (domchgstack[k].boundval <= curLower(domchgstack[k])) {
        if (domchgstack[k].boundval < curLower(domchgstack[k]))
          continue;
        if (lowerPosRef(domchgstack[k]) != -1) continue;
      }
    } else {
      if (domchgstack[k].boundval >= curUpper(domchgstack[k])) {
        if (domchgstack[k].boundval > curUpper(domchgstack[k]))
          continue;
        if (upperPosRef(domchgstack[k]) != -1) continue;
      }
    }

    changeBound(domchgstack[k], Reason::branching());
    if (!infeasible_) propagate();
    if (infeasible_) return;
  }

  for (; k < stacksize; ++k) {
    // Tell the debug solution about EVERY entry of the node's stack, including
    // those already in effect -- a propagate() in the loop above may already
    // have derived this exact bound.  Skipping the notification for them left
    // a change that is BOTH on the node's stack AND in force absent from
    // conflictingBounds, so a later non-branching deduction in the same node
    // looked as though it had excluded the debug solution unaided: a false
    // "EXCLUDED" report, and a false nodePruned assert.  (Observed on
    // general20-20-10-20-20-4: row 37 pinned to equality at lb 1.03125 by the
    // branch, debug-solution activity 0.712838, zero tracked entries.)
    mipsolver->mipdata_->debugSolution.boundChangeAdded(*this, domchgstack[k],
                                                        true);

    if (domchgstack[k].boundtype == BeersBoundType::kLower &&
        domchgstack[k].boundval <= curLower(domchgstack[k]))
      continue;
    if (domchgstack[k].boundtype == BeersBoundType::kUpper &&
        domchgstack[k].boundval >= curUpper(domchgstack[k]))
      continue;

    changeBound(domchgstack[k], Reason::unspecified());
    if (!infeasible_) propagate();
    if (infeasible_) break;
  }
}

void BeersDomain::backtrackToGlobal() {
  BeersInt k = BeersInt(domchgstack_.size()) - 1;
  bool old_infeasible = infeasible_;
  Reason old_reason = infeasible_reason;

  if (infeasible_ && infeasible_pos == BeersInt(domchgstack_.size())) {
    assert(old_infeasible);
    assert(k == BeersInt(domchgstack_.size()) - 1);
    infeasible_ = false;
    infeasible_reason = Reason::unspecified();
  }

  while (k >= 0) {
    double prevbound = prevboundval_[k].first;
    BeersInt prevpos = prevboundval_[k].second;
    assert(prevpos < k);

    mipsolver->mipdata_->debugSolution.boundChangeRemoved(*this,
                                                          domchgstack_[k]);

    {
      BeersInt& slot = posSlot(domchgstack_[k]);
      assert(slot == k);
      slot = prevpos;
    }

    if (prevbound != domchgstack_[k].boundval) {
      // change back to global bound
      doChangeBound({prevbound, domchgstack_[k].column,
                     domchgstack_[k].boundtype, domchgstack_[k].isRow});
    }

    if (infeasible_ && infeasible_pos == k) {
      assert(old_infeasible);
      assert(k == BeersInt(domchgstack_.size()) - 1);
      infeasible_ = false;
      infeasible_reason = Reason::unspecified();
    }

    --k;
  }

  if (old_infeasible) {
    markPropagateCut(old_reason);
    infeasible_reason = Reason::unspecified();
    infeasible_ = false;
  }

  BeersInt numreason = domchgreason_.size();
  for (BeersInt i = k + 1; i < numreason; ++i)
    markPropagateCut(domchgreason_[i]);

  domchgstack_.clear();

  stackFloor_ = 0;
  stackWatchPos_ = -1;
  complMarksLivePos_ = 0;
  anchoredRowsInvalidate();
  prevboundval_.clear();
  domchgreason_.clear();
  domchgflags_.clear();
  branchPos_.clear();
}

BeersDomainChange BeersDomain::backtrack() {
  BeersInt k = BeersInt(domchgstack_.size()) - 1;
  bool old_infeasible = infeasible_;
  Reason old_reason = infeasible_reason;

  if (infeasible_ && infeasible_pos == BeersInt(domchgstack_.size())) {
    assert(old_infeasible);
    assert(k == BeersInt(domchgstack_.size()) - 1);
    infeasible_ = false;
    infeasible_reason = Reason::unspecified();
  }
  while (k >= 0) {
    double prevbound = prevboundval_[k].first;
    BeersInt prevpos = prevboundval_[k].second;
    assert(prevpos < k);

    mipsolver->mipdata_->debugSolution.boundChangeRemoved(*this,
                                                          domchgstack_[k]);

    {
      BeersInt& slot = posSlot(domchgstack_[k]);
      assert(slot == k);
      slot = prevpos;
    }
    if (prevpos != -1) domchgflags_[prevpos] &= ~kDomchgSuperseded;

    // change back to global bound; an entry pushed after the last flag
    // clearing still has its complementarity marks set
    doChangeBound({prevbound, domchgstack_[k].column,
                   domchgstack_[k].boundtype, domchgstack_[k].isRow},
                  k < complMarksLivePos_);

    if (infeasible_ && infeasible_pos == k) {
      assert(old_infeasible);
      assert(k == BeersInt(domchgstack_.size()) - 1);
      infeasible_ = false;
      infeasible_reason = Reason::unspecified();
    }

    if (domchgreason_[k].type == Reason::kBranching) {
      branchPos_.pop_back();
      break;
    }

    --k;
  }

  if (old_infeasible) {
    markPropagateCut(old_reason);
    infeasible_reason = Reason::unspecified();
    infeasible_ = false;
  }

  BeersInt numreason = domchgreason_.size();
  for (BeersInt i = k + 1; i < numreason; ++i)
    markPropagateCut(domchgreason_[i]);

  if (k < 0) {
    if (stackWatchPos_ > 0) stackWatchPos_ = -1;
    anchoredRowsBacktracked(0);
    domchgstack_.clear();
    stackFloor_ = 0;
    complMarksLivePos_ = 0;
    prevboundval_.clear();
    domchgreason_.clear();
    domchgflags_.clear();
    branchPos_.clear();
    return BeersDomainChange({0.0, -1, BeersBoundType::kLower});
  }

  BeersDomainChange backtrackboundchg = domchgstack_[k];
  domchgstack_.erase(domchgstack_.begin() + k, domchgstack_.end());
  if (stackFloor_ > k) stackFloor_ = k;
  if (stackWatchPos_ > k) stackWatchPos_ = -1;
  if (complMarksLivePos_ > k) complMarksLivePos_ = k;
  anchoredRowsBacktracked(k);
  domchgreason_.resize(k);
  prevboundval_.resize(k);
  domchgflags_.resize(k);

  return backtrackboundchg;
}

bool BeersDomain::propagate() {
  std::vector<BeersInt> propagateinds;

  auto havePropagationRows = [&]() {
    if (!propagateinds_.empty()) return true;

    if (objProp_.isActive() && objProp_.shouldBePropagated()) return true;

    for (const auto& cutpoolprop : cutpoolpropagation) {
      if (!cutpoolprop.propagatecutinds_.empty()) return true;
    }

    for (const auto& conflictprop : conflictPoolPropagation) {
      if (!conflictprop.propagateConflictInds_.empty()) return true;
    }

    return false;
  };

  if (!havePropagationRows()) return false;

  size_t changedboundsize = 2 * mipsolver->mipdata_->ARvalue_.size();

  for (const auto& cutpoolprop : cutpoolpropagation)
    changedboundsize = std::max(
        changedboundsize, cutpoolprop.cutpool->getMatrix().nonzeroCapacity());

  // Scratch space for the bound changes a propagation round deduces; reuse a
  // per-object buffer (it only ever grows) instead of a per-call allocation.
  // Per-object, NOT static: the parallel root probe's workers propagate on
  // their own private BeersDomain copies concurrently, and
  // propagate() is not re-entrant on a single domain, so one buffer per
  // domain is safe. (perf measurements: docs/internal/misc.md)
  if (changedboundbuf_.size() < changedboundsize)
    changedboundbuf_.resize(changedboundsize);
  BeersDomainChange* changedbounds = changedboundbuf_.data();

  BeersInt rounds = 0;
  while (havePropagationRows()) {
    if (propagateRoundLimit_ >= 0 && rounds++ >= propagateRoundLimit_) break;
    if (objProp_.isActive()) objProp_.propagate();

    const BeersInt numConflictPools = conflictPoolPropagation.size();
    for (BeersInt conflictPool = 0; conflictPool < numConflictPools;
         ++conflictPool) {
      auto& conflictprop = conflictPoolPropagation[conflictPool];
      while (!conflictprop.propagateConflictInds_.empty()) {
        propagateinds.swap(conflictprop.propagateConflictInds_);

        for (BeersInt conflict : propagateinds)
          conflictprop.propagateConflict(conflict);

        propagateinds.clear();
      }
    }

    if (!propagateinds_.empty()) {
      propagateinds.swap(propagateinds_);

      BeersInt numproprows = propagateinds.size();
      prop_work_ += numproprows;
      const BeersInt* ARstart = mipsolver->mipdata_->ARstart_.data();
      for (BeersInt i = 0; i != numproprows; ++i) {
        BeersInt row = propagateinds[i];
        propagateflags_[row] = 0;
        prop_row_entries_ += ARstart[row + 1] - ARstart[row];
      }

      if (!infeasible_) {
        propRowNumChangedBounds_.assign(
            numproprows, std::make_pair(BeersInt{0}, BeersInt{0}));

        // Both sides in one scan, except under the shadow instruments,
        // which need the separate per-side scans.
        const bool propRowBoth =
            propRowSkipMode() != PropRowSkip::kShadow &&
            !propFusedCapacityShadowOn();
        auto propagateIndex = [&](BeersInt k) {
          BeersInt i = propagateinds[k];
          BeersInt start = mipsolver->mipdata_->ARstart_[i];
          BeersInt end = mipsolver->mipdata_->ARstart_[i + 1];
          BeersInt Rlen = end - start;
          const BeersInt* Rindex = mipsolver->mipdata_->ARindex_.data() + start;
          const double* Rvalue = mipsolver->mipdata_->ARvalue_.data() + start;
          // A long row whose scanned sides each have one infinite
          // contribution, from its anchor
          if (Rlen >= kAnchoredRowMinLen &&
              anchoredRowScan(i, propRowBoth, &changedbounds[2 * start],
                              propRowNumChangedBounds_[k].first,
                              propRowNumChangedBounds_[k].second))
            return;
          bool recomputeCapThreshold = false;
          // The first full scan of the row below also computes its capacity
          // threshold
          double fusedcap = 0.0;
          bool havecap = false;

          // Use the node-local (mutable) row bounds so that row-active
          // complementarity branching, which tightens row_upper_/row_lower_,
          // propagates to implied column bounds.  These equal the model row
          // bounds for every row that has not been branched on.
          // Both sides in one scan when propRowBoth (same output).
          const bool doupper =
              row_upper_[i] != kBeersInf &&
              (activitymaxinf_[i] != 0 ||
               activitymax_[i] > row_upper_[i] + mipsolver->mipdata_->feastol);
          if (doupper && propRowBoth && activitymininf_[i] <= 1) {
            activitymin_[i].renormalize();
            const bool dolower =
                row_lower_[i] != -kBeersInf &&
                (activitymininf_[i] != 0 ||
                 activitymin_[i] <
                     row_lower_[i] - mipsolver->mipdata_->feastol);
            if (dolower && activitymaxinf_[i] <= 1) {
              activitymax_[i].renormalize();
              propagateRowBoth(Rindex, Rvalue, Rlen, row_upper_[i],
                               activitymin_[i], activitymininf_[i],
                               row_lower_[i], activitymax_[i],
                               activitymaxinf_[i], &changedbounds[2 * start],
                               propRowNumChangedBounds_[k].first,
                               propRowNumChangedBounds_[k].second,
                               &fusedcap);
              capacityThreshold_[i] = fusedcap;
              return;
            }
          }
          if (doupper) {
            activitymin_[i].renormalize();
            const bool cap = activitymininf_[i] <= 1;
            propRowNumChangedBounds_[k].first = propagateRowUpper(
                Rindex, Rvalue, Rlen, row_upper_[i], activitymin_[i],
                activitymininf_[i], &changedbounds[2 * start],
                cap ? &fusedcap : nullptr);
            havecap = cap;

            recomputeCapThreshold = true;
          }

          if (row_lower_[i] != -kBeersInf &&
              (activitymininf_[i] != 0 ||
               activitymin_[i] < row_lower_[i] - mipsolver->mipdata_->feastol)) {
            activitymax_[i].renormalize();
            const bool cap = !havecap && activitymaxinf_[i] <= 1;
            propRowNumChangedBounds_[k].second = propagateRowLower(
                Rindex, Rvalue, Rlen, row_lower_[i], activitymax_[i],
                activitymaxinf_[i],
                &changedbounds[2 * start + propRowNumChangedBounds_[k].first],
                cap ? &fusedcap : nullptr);
            havecap = havecap || cap;

            recomputeCapThreshold = true;
          }

          if (recomputeCapThreshold) {
            if (!havecap) {
              recomputeCapacityThreshold(i);
            } else if (propFusedCapacityShadowOn()) {
              recomputeCapacityThreshold(i);
              propFusedCapacityShadowCheck(fusedcap, capacityThreshold_[i]);
            } else {
              capacityThreshold_[i] = fusedcap;
            }
          }
        };

        // printf("numproprows (model): %" BEERSINT_FORMAT "\n", numproprows);

        for (BeersInt k = 0; k != numproprows; ++k) propagateIndex(k);

        for (BeersInt k = 0; k != numproprows; ++k) {
          BeersInt i = propagateinds[k];

          if (propRowNumChangedBounds_[k].first != 0) {
            BeersInt start = 2 * mipsolver->mipdata_->ARstart_[i];
            BeersInt end = start + propRowNumChangedBounds_[k].first;
            for (BeersInt j = start; j != end && !infeasible_; ++j)
              changeBound(changedbounds[j], Reason::modelRowUpper(i));

            if (infeasible_) break;
          }
          if (propRowNumChangedBounds_[k].second != 0) {
            BeersInt start = 2 * mipsolver->mipdata_->ARstart_[i] +
                             propRowNumChangedBounds_[k].first;
            BeersInt end = start + propRowNumChangedBounds_[k].second;
            for (BeersInt j = start; j != end && !infeasible_; ++j)
              changeBound(changedbounds[j], Reason::modelRowLower(i));

            if (infeasible_) break;
          }
        }
      }

      propagateinds.clear();
    }

    const BeersInt numpools = cutpoolpropagation.size();
    for (BeersInt cutpool = 0; cutpool != numpools; ++cutpool) {
      auto& cutpoolprop = cutpoolpropagation[cutpool];
      if (!cutpoolprop.propagatecutinds_.empty()) {
        propagateinds.swap(cutpoolprop.propagatecutinds_);

        BeersInt numproprows = propagateinds.size();
      prop_work_ += numproprows;
        const BeersDynamicRowMatrix& cutmatrix =
            cutpoolprop.cutpool->getMatrix();
        for (BeersInt i = 0; i != numproprows; ++i) {
          BeersInt cut = propagateinds[i];
          cutpoolprop.propagatecutflags_[cut] &= 2;
          if (!(cutpoolprop.propagatecutflags_[cut] & 2))
            prop_row_entries_ +=
                cutmatrix.getRowEnd(cut) - cutmatrix.getRowStart(cut);
        }

        if (!infeasible_) {
          propRowNumChangedBounds_.assign(
              numproprows, std::make_pair(BeersInt{0}, BeersInt{0}));

          auto propagateIndex = [&](BeersInt k) {
            BeersInt i = propagateinds[k];
            // first check if cut is marked as deleted
            if (cutpoolprop.propagatecutflags_[i] & 2) return;

            BeersInt Rlen;
            const BeersInt* Rindex;
            const double* Rvalue;
            cutpoolprop.cutpool->getCut(i, Rlen, Rindex, Rvalue);
            cutpoolprop.activitycuts_[i].renormalize();

            propRowNumChangedBounds_[k].first = propagateRowUpper(
                Rindex, Rvalue, Rlen, cutpoolprop.cutpool->getRhs()[i],
                cutpoolprop.activitycuts_[i], cutpoolprop.activitycutsinf_[i],
                &changedbounds[cutpoolprop.cutpool->getMatrix().getRowStart(
                    i)]);

            cutpoolprop.recomputeCapacityThreshold(i);
          };

          // printf("numproprows (cuts): %" BEERSINT_FORMAT "\n", numproprows);

          for (BeersInt k = 0; k != numproprows; ++k) propagateIndex(k);

          for (BeersInt k = 0; k != numproprows; ++k) {
            BeersInt i = propagateinds[k];
            if (propRowNumChangedBounds_[k].first != 0) {
              cutpoolprop.cutpool->resetAge(
                  i, mipsolver->mipdata_->parallelLockActive());
              BeersInt start = cutpoolprop.cutpool->getMatrix().getRowStart(i);
              BeersInt end = start + propRowNumChangedBounds_[k].first;
              for (BeersInt j = start; j != end && !infeasible_; ++j)
                changeBound(changedbounds[j], Reason::cut(cutpool, i));
            }

            if (infeasible_) break;
          }
        }

        propagateinds.clear();
      }
    }

    // After the generic queues have drained, complementarity deductions from
    // the tightened bounds may fix additional pair sides; their bound
    // changes re-seed the queues, so the loop continues to a joint fixpoint.
    // Terminates: every deduction sets an upper bound to zero or pins a row,
    // each of which can happen at most once per pair.
    static const bool node_profile = std::getenv("BEERS_NODE_PROFILE") != nullptr;
    if (!infeasible_ && !havePropagationRows()) {
      if (node_profile) {
        const size_t _c0 = domchgstack_.size();
        const bool _inf0 = infeasible_;
        const double _t0 = mipsolver->timer_.read();
        propagateComplementarity();
        mipsolver->mipdata_->compl_prop_time_ += mipsolver->timer_.read() - _t0;
        mipsolver->mipdata_->compl_prop_changes_ +=
            (int64_t)(domchgstack_.size() - _c0);
        if (!_inf0 && infeasible_) ++mipsolver->mipdata_->compl_prop_infeas_;
        ++mipsolver->mipdata_->compl_prop_calls_;
      } else {
        propagateComplementarity();
      }
    }
  }

  return true;
}

double BeersDomain::getColLowerPos(BeersInt col, BeersInt stackpos,
                                   BeersInt& pos) const {
  double lb = col_lower_[col];
  pos = colLowerPos_[col];
  while (pos > stackpos || (pos != -1 && prevboundval_[pos].first == lb)) {
    lb = prevboundval_[pos].first;
    pos = prevboundval_[pos].second;
  }
  return lb;
}

double BeersDomain::getColUpperPos(BeersInt col, BeersInt stackpos,
                                   BeersInt& pos) const {
  double ub = col_upper_[col];
  pos = colUpperPos_[col];
  while (pos > stackpos || (pos != -1 && prevboundval_[pos].first == ub)) {
    ub = prevboundval_[pos].first;
    pos = prevboundval_[pos].second;
  }
  return ub;
}

void BeersDomain::conflictAnalysis(BeersConflictPool& conflictPool,
                                   BeersDomain& globaldom,
                                   BeersPseudocost& pseudocost) {
  // Complementarity branchings are disjunctions over PAIRS of variables
  // (ub(s)=0 OR ub(lambda)=0); the conflict machinery assumes the negation of
  // a branching bound is the complementary bound of the SAME variable, which
  // does not hold here -- derived conflicts can cut off feasible regions.
  if (!mipsolver->model_->bilevel_.pairs.empty() ||
      !mipsolver->model_->bilevel_.row_pairs.empty())
    return;

  if (&globaldom == this) return;
  if (globaldom.infeasible() || !infeasible_) return;
  if (stackHasRowChange()) return;

  // Not sure how this should be modified for the workers.
  globaldom.propagate();
  if (globaldom.infeasible()) return;

  ConflictSet conflictSet(*this, globaldom);

  conflictSet.conflictAnalysis(conflictPool, pseudocost);
}

void BeersDomain::conflictAnalysis(const BeersInt* proofinds,
                                   const double* proofvals, BeersInt prooflen,
                                   double proofrhs,
                                   BeersConflictPool& conflictPool,
                                   BeersDomain& globaldom,
                                   BeersPseudocost& pseudocost) {
  // Complementarity branchings are disjunctions over PAIRS of variables
  // (ub(s)=0 OR ub(lambda)=0); the conflict machinery assumes the negation of
  // a branching bound is the complementary bound of the SAME variable, which
  // does not hold here -- derived conflicts can cut off feasible regions.
  if (!mipsolver->model_->bilevel_.pairs.empty() ||
      !mipsolver->model_->bilevel_.row_pairs.empty())
    return;

  if (&globaldom == this) return;

  if (globaldom.infeasible()) return;
  if (stackHasRowChange()) return;

  globaldom.propagate();
  if (globaldom.infeasible()) return;

  ConflictSet conflictSet(*this, globaldom);
  conflictSet.conflictAnalysis(proofinds, proofvals, prooflen, proofrhs,
                               conflictPool, pseudocost);
}

void BeersDomain::conflictAnalyzeReconvergence(
    const BeersDomainChange& domchg, const BeersInt* proofinds,
    const double* proofvals, BeersInt prooflen, double proofrhs,
    BeersConflictPool& conflictPool, BeersDomain& globaldom,
    BeersPseudocost& pseudocost) {
  // Complementarity branchings are disjunctions over PAIRS of variables
  // (ub(s)=0 OR ub(lambda)=0); the conflict machinery assumes the negation of
  // a branching bound is the complementary bound of the SAME variable, which
  // does not hold here -- derived conflicts can cut off feasible regions.
  if (!mipsolver->model_->bilevel_.pairs.empty() ||
      !mipsolver->model_->bilevel_.row_pairs.empty())
    return;

  if (&globaldom == this) return;

  if (globaldom.infeasible()) return;

  globaldom.propagate();
  if (globaldom.infeasible()) return;

  ConflictSet conflictSet(*this, globaldom);

  BeersInt ninfmin;
  BeersCDouble activitymin;
  globaldom.computeMinActivity(0, prooflen, proofinds, proofvals, ninfmin,
                               activitymin);
  if (ninfmin != 0) return;

  if (!conflictSet.explainBoundChangeLeq(
          conflictSet.reconvergenceFrontier,
          ConflictSet::LocalDomChg{BeersInt(domchgstack_.size()), domchg},
          proofinds, proofvals, prooflen, proofrhs, double(activitymin)))
    return;

  if (10 * conflictSet.resolvedDomainChanges.size() >
      1000 + 3 * mipsolver->mipdata_->integral_cols.size())
    return;

  conflictSet.reconvergenceFrontier.insert(
      conflictSet.resolvedDomainChanges.begin(),
      conflictSet.resolvedDomainChanges.end());

  BeersInt depth = branchPos_.size();

  while (depth > 0) {
    BeersInt branchPos = branchPos_[depth - 1];
    if (domchgstack_[branchPos].boundval != prevboundval_[branchPos].first)
      break;

    --depth;
  }

  conflictSet.resolveDepth(conflictSet.reconvergenceFrontier, depth, 0,
                           pseudocost);
  conflictPool.addReconvergenceCut(*this, conflictSet.reconvergenceFrontier,
                                   domchg);
}

void BeersDomain::tightenCoefficients(BeersInt* inds, double* vals,
                                      BeersInt len, double& rhs) const {
  BeersCDouble maxactivity = 0;

  for (BeersInt i = 0; i != len; ++i) {
    if (vals[i] > 0) {
      if (col_upper_[inds[i]] == kBeersInf) return;

      maxactivity += static_cast<BeersCDouble>(col_upper_[inds[i]]) * vals[i];
    } else {
      if (col_lower_[inds[i]] == -kBeersInf) return;

      maxactivity += static_cast<BeersCDouble>(col_lower_[inds[i]]) * vals[i];
    }
  }

  BeersCDouble maxabscoef = maxactivity - rhs;
  if (maxabscoef > mipsolver->mipdata_->feastol) {
    // An integer column's coefficient may be cut to any magnitude d at or
    // above maxactivity - rhs, with the side lowered by (|a| - d) times the
    // bound the term attains its maximum at; d is that difference rounded
    // up, the side is summed exactly and rounded up once.
    const double d = beersRoundCutRhs(maxabscoef, BeersCutSense::kLe);
    BeersCDouble upper = rhs;
    BeersInt tightened = 0;
    for (BeersInt i = 0; i != len; ++i) {
      if (mipsolver->isColContinuous(inds[i])) continue;
      if (vals[i] > d) {
        BeersCDouble delta = BeersCDouble(vals[i]) - d;
        upper -= delta * col_upper_[inds[i]];
        vals[i] = d;
        ++tightened;
      } else if (vals[i] < -d) {
        BeersCDouble delta = BeersCDouble(-vals[i]) - d;
        upper += delta * col_lower_[inds[i]];
        vals[i] = -d;
        ++tightened;
      }
    }

    if (tightened != 0) {
      // printf("tightened %" BEERSINT_FORMAT " coefficients, rhs changed from
      // %g to %g\n",
      //       tightened, rhs, double(upper));
      rhs = beersRoundCutRhs(upper, BeersCutSense::kLe);
    }
  }
}

double BeersDomain::getMinCutActivity(const BeersCutPool& cutpool,
                                      BeersInt cut) const {
  for (auto& cutpoolprop : cutpoolpropagation) {
    if (cutpoolprop.cutpool == &cutpool) {
      // assert((cutpoolprop.propagatecutflags_[cut] & 2) == 0);

      return cut < (BeersInt)cutpoolprop.propagatecutflags_.size() &&
                     (cutpoolprop.propagatecutflags_[cut] & 2) == 0 &&
                     cutpoolprop.activitycutsinf_[cut] == 0
                 ? double(cutpoolprop.activitycuts_[cut])
                 : -kBeersInf;
    }
  }

  return -kBeersInf;
}

BeersDomainChange BeersDomain::flip(const BeersDomainChange& domchg) const {
  if (domchg.boundtype == BeersBoundType::kLower) {
    BeersDomainChange flipped{domchg.boundval - mipsolver->mipdata_->feastol,
                              domchg.column, BeersBoundType::kUpper};
    if (mipsolver->isColIntegral(domchg.column))
      flipped.boundval = std::floor(flipped.boundval);
    return flipped;
  } else {
    BeersDomainChange flipped{domchg.boundval + mipsolver->mipdata_->feastol,
                              domchg.column, BeersBoundType::kLower};
    if (mipsolver->isColIntegral(domchg.column))
      flipped.boundval = std::ceil(flipped.boundval);
    return flipped;
  }
}

double BeersDomain::feastol() const { return mipsolver->mipdata_->feastol; }

BeersDomain::ConflictSet::ConflictSet(BeersDomain& localdom_,
                                      const BeersDomain& globaldom_)
    : localdom(localdom_),
      globaldom(globaldom_),
      reasonSideFrontier(),
      reconvergenceFrontier(),
      resolveQueue(),
      resolvedDomainChanges() {}

static inline double computePrio(double val, double bound, double globalbound,
                                 int64_t numnodes) {
  return std::fabs(val * (bound - globalbound) *
                   static_cast<double>(1 + numnodes));
}

bool BeersDomain::ConflictSet::explainBoundChangeGeq(
    const std::set<LocalDomChg>& currentFrontier, const LocalDomChg& domchg,
    const BeersInt* inds, const double* vals, BeersInt len, double rhs,
    double maxAct) {
  if (maxAct == kBeersInf || std::abs(maxAct) > kBeersInvMacheps) return false;

  // get the coefficient value of the column for which we want to explain
  // the bound change
  double domchgVal = 0;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  BeersCDouble M = maxAct;
  for (BeersInt i = 0; i < len; ++i) {
    BeersInt col = inds[i];

    if (col == domchg.domchg.column) {
      domchgVal = vals[i];
      continue;
    }

    ResolveCandidate cand;
    cand.valuePos = i;

    if (vals[i] > 0) {
      double ub = localdom.getColUpperPos(col, domchg.pos, cand.boundPos);
      if (globaldom.col_upper_[col] <= ub || cand.boundPos == -1) continue;
      auto it =
          currentFrontier.find(LocalDomChg{cand.boundPos, BeersDomainChange()});
      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_upper_[col])
          M += vals[i] * (static_cast<BeersCDouble>(cand.baseBound) -
                          globaldom.col_upper_[col]);
        if (cand.baseBound <= ub) continue;
      } else
        cand.baseBound = globaldom.col_upper_[col];

      cand.delta = vals[i] * (ub - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    } else {
      double lb = localdom.getColLowerPos(col, domchg.pos, cand.boundPos);
      if (globaldom.col_lower_[col] >= lb || cand.boundPos == -1) continue;
      auto it =
          currentFrontier.find(LocalDomChg{cand.boundPos, BeersDomainChange()});

      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_lower_[col])
          M += vals[i] * (static_cast<BeersCDouble>(cand.baseBound) -
                          globaldom.col_lower_[col]);
        if (cand.baseBound >= lb) continue;
      } else
        cand.baseBound = globaldom.col_lower_[col];

      cand.delta = vals[i] * (lb - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    }

    resolveBuffer.push_back(cand);
  }

  if (domchgVal == 0) return false;

  pdqsort(resolveBuffer.begin(), resolveBuffer.end());

  // to explain the bound change we start from the bound constraint,
  // multiply it by the columns coefficient in the constraint. Then the
  // bound constraint is a0 * x0 >= b0 and the constraint
  // a0 * x0 + \sum ai * xi >= b. Let the max activity of \sum ai xi be M,
  // then the constraint yields the bound a0 * x0 >= b - M. If M is
  // sufficiently small the bound constraint is implied. Therefore we
  // decrease M by updating it with the stronger local bounds until
  // M <= b - b0 holds.
  double b0 = domchg.domchg.boundval;
  if (!localdom.mipsolver->isColContinuous(domchg.domchg.column)) {
    // in case of an integral variable the bound was rounded and can be
    // relaxed by 1-feastol. We use 1 - 10 * feastol for numerical safety.
    if (domchg.domchg.boundtype == BeersBoundType::kLower)
      b0 -= (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
    else
      b0 += (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
  } else {
    // for a continuous variable we relax the bound by epsilon to
    // accommodate for tiny rounding errors
    if (domchg.domchg.boundtype == BeersBoundType::kLower)
      b0 -= localdom.mipsolver->mipdata_->epsilon;
    else
      b0 += localdom.mipsolver->mipdata_->epsilon;
  }

  // now multiply the bound constraint with the coefficient value in the
  // constraint to obtain b0
  b0 *= domchgVal;

  // compute the lower bound of M that is necessary
  double Mupper = rhs - b0;

  // M is the current residual activity initially
  if (domchgVal < 0)
    M -= static_cast<BeersCDouble>(domchgVal) *
         globaldom.col_lower_[domchg.domchg.column];
  else
    M -= static_cast<BeersCDouble>(domchgVal) *
         globaldom.col_upper_[domchg.domchg.column];

  return resolveLinearGeq(M, Mupper, vals);
}

bool BeersDomain::ConflictSet::explainBoundChangeLeq(
    const std::set<LocalDomChg>& currentFrontier, const LocalDomChg& domchg,
    const BeersInt* inds, const double* vals, BeersInt len, double rhs,
    double minAct) {
  if (minAct == -kBeersInf || std::abs(minAct) > kBeersInvMacheps) return false;
  // get the coefficient value of the column for which we want to explain
  // the bound change
  double domchgVal = 0;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  BeersCDouble M = minAct;
  for (BeersInt i = 0; i < len; ++i) {
    BeersInt col = inds[i];

    if (col == domchg.domchg.column) {
      domchgVal = vals[i];
      continue;
    }

    ResolveCandidate cand;
    cand.valuePos = i;

    if (vals[i] > 0) {
      double lb = localdom.getColLowerPos(col, domchg.pos, cand.boundPos);
      if (globaldom.col_lower_[col] >= lb || cand.boundPos == -1) continue;
      auto it =
          currentFrontier.find(LocalDomChg{cand.boundPos, BeersDomainChange()});

      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_lower_[col])
          M += vals[i] * (static_cast<BeersCDouble>(cand.baseBound) -
                          globaldom.col_lower_[col]);
        if (cand.baseBound >= lb) continue;
      } else
        cand.baseBound = globaldom.col_lower_[col];

      cand.delta = vals[i] * (lb - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    } else {
      double ub = localdom.getColUpperPos(col, domchg.pos, cand.boundPos);
      if (globaldom.col_upper_[col] <= ub || cand.boundPos == -1) continue;
      auto it =
          currentFrontier.find(LocalDomChg{cand.boundPos, BeersDomainChange()});
      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_upper_[col])
          M += vals[i] * (static_cast<BeersCDouble>(cand.baseBound) -
                          globaldom.col_upper_[col]);
        if (cand.baseBound <= ub) continue;
      } else
        cand.baseBound = globaldom.col_upper_[col];

      cand.delta = vals[i] * (ub - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    }

    resolveBuffer.push_back(cand);
  }

  if (domchgVal == 0) return false;

  pdqsort(resolveBuffer.begin(), resolveBuffer.end());

  assert(domchgVal != 0);

  // to explain the bound change we start from the bound constraint,
  // multiply it by the columns coefficient in the constraint. Then the
  // bound constraint is a0 * x0 <= b0 and the constraint
  // a0 * x0 + \sum ai * xi <= b. Let the min activity of \sum ai xi be M,
  // then the constraint yields the bound a0 * x0 <= b - M. If M is
  // sufficiently large the bound constraint is implied. Therefore we
  // increase M by updating it with the stronger local bounds until
  // M >= b - b0 holds.
  double b0 = domchg.domchg.boundval;
  if (!localdom.mipsolver->isColContinuous(domchg.domchg.column)) {
    // in case of an integral variable the bound was rounded and can be
    // relaxed by 1-feastol. We use 1 - 10 * feastol for numerical safety
    if (domchg.domchg.boundtype == BeersBoundType::kLower)
      b0 -= (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
    else
      b0 += (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
  } else {
    // for a continuous variable we relax the bound by epsilon to
    // accommodate for tiny rounding errors
    if (domchg.domchg.boundtype == BeersBoundType::kLower)
      b0 -= localdom.mipsolver->mipdata_->epsilon;
    else
      b0 += localdom.mipsolver->mipdata_->epsilon;
  }

  // now multiply the bound constraint with the coefficient value in the
  // constraint to obtain b0
  b0 *= domchgVal;

  // compute the lower bound of M that is necessary
  double Mlower = rhs - b0;

  // M is the global residual activity initially
  if (domchgVal < 0)
    M -= static_cast<BeersCDouble>(domchgVal) *
         globaldom.col_upper_[domchg.domchg.column];
  else
    M -= static_cast<BeersCDouble>(domchgVal) *
         globaldom.col_lower_[domchg.domchg.column];

  return resolveLinearLeq(M, Mlower, vals);
}

bool BeersDomain::ConflictSet::resolveLinearGeq(BeersCDouble M, double Mupper,
                                                const double* vals) {
  resolvedDomainChanges.clear();
  double covered = double(M - Mupper);
  if (covered > 0) {
    for (const auto& reasonDomchg : resolveBuffer) {
      LocalDomChg locdomchg;
      locdomchg.pos = reasonDomchg.boundPos;
      locdomchg.domchg = localdom.domchgstack_[reasonDomchg.boundPos];
      M += reasonDomchg.delta;
      resolvedDomainChanges.push_back(locdomchg);
      assert(resolvedDomainChanges.back().pos >= 0);
      assert(resolvedDomainChanges.back().pos <
             (BeersInt)localdom.domchgstack_.size());
      covered = double(M - Mupper);
      if (covered <= 0) break;
    }

    if (covered > 0) return false;

    if (covered < -localdom.feastol()) {
      // there is room for relaxing bounds / dropping unneeded bound changes
      // from the explanation
      // BeersInt numRelaxed = 0;
      // BeersInt numDropped = 0;
      for (BeersInt k = resolvedDomainChanges.size() - 1; k >= 0; --k) {
        ResolveCandidate& reasonDomchg = resolveBuffer[k];
        LocalDomChg& locdomchg = resolvedDomainChanges[k];
        BeersInt i = reasonDomchg.valuePos;
        BeersInt col = locdomchg.domchg.column;
        if (locdomchg.domchg.boundtype == BeersBoundType::kLower) {
          double lb = locdomchg.domchg.boundval;
          double glb = reasonDomchg.baseBound;
          double relaxLb =
              double(((Mupper - (M - reasonDomchg.delta)) / vals[i]) + glb);
          if (!localdom.mipsolver->isColContinuous(col))
            relaxLb = std::ceil(relaxLb);

          if (relaxLb - lb >= -localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxLb;

          // only drop if the explanation stays valid without this entry
          if (relaxLb - glb <= localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mupper <= localdom.feastol()) {
            // domain change can be fully removed from conflict
            BeersInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            if (!localdom.walkBoundChain(locdomchg.pos, relaxLb, BeersInt{1}))
              return false;

            // bound can be relaxed
            M += vals[i] * (static_cast<BeersCDouble>(relaxLb) - lb);
            // ++numRelaxed;
          }

          covered = double(M - Mupper);
          if (covered >= -localdom.feastol()) break;
        } else {
          double ub = locdomchg.domchg.boundval;
          double gub = reasonDomchg.baseBound;
          double relaxUb =
              double(((Mupper - (M - reasonDomchg.delta)) / vals[i]) + gub);
          if (!localdom.mipsolver->isColContinuous(col))
            relaxUb = std::floor(relaxUb);

          if (relaxUb - ub <= localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxUb;

          // only drop if the explanation stays valid without this entry
          if (relaxUb - gub >= -localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mupper <= localdom.feastol()) {
            // domain change can be fully removed from conflict
            BeersInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            // bound can be relaxed
            if (!localdom.walkBoundChain(locdomchg.pos, relaxUb, BeersInt{-1}))
              return false;

            M += vals[i] * (static_cast<BeersCDouble>(relaxUb) - ub);
            // ++numRelaxed;
          }

          covered = double(M - Mupper);
          if (covered >= -localdom.feastol()) break;
        }
      }

      // if (numRelaxed + numDropped)
      //   printf("relaxed %d and dropped %d of %d resolved domain changes\n",
      //          (int)numRelaxed, (int)numDropped,
      //          (int)resolvedDomainChanges.size());

      assert(covered <= localdom.mipsolver->mipdata_->feastol);
    }
  }

  return true;
}

bool BeersDomain::ConflictSet::resolveLinearLeq(BeersCDouble M, double Mlower,
                                                const double* vals) {
  resolvedDomainChanges.clear();
  double covered = double(M - Mlower);
  if (covered < 0) {
    for (const auto& reasonDomchg : resolveBuffer) {
      LocalDomChg locdomchg;
      locdomchg.pos = reasonDomchg.boundPos;
      locdomchg.domchg = localdom.domchgstack_[reasonDomchg.boundPos];
      M += reasonDomchg.delta;
      resolvedDomainChanges.push_back(locdomchg);
      assert(resolvedDomainChanges.back().pos >= 0);
      assert(resolvedDomainChanges.back().pos <
             (BeersInt)localdom.domchgstack_.size());
      covered = double(M - Mlower);
      if (covered >= 0) break;
    }

    if (covered < 0) {
      // printf("local bounds reach only value of %.12g, need at least
      // %.12g\n",
      //        M, Mlower);
      return false;
    }

    if (covered > localdom.feastol()) {
      // there is room for relaxing bounds / dropping unneeded bound changes
      // from the explanation
      // BeersInt numRelaxed = 0;
      // BeersInt numDropped = 0;
      for (BeersInt k = resolvedDomainChanges.size() - 1; k >= 0; --k) {
        ResolveCandidate& reasonDomchg = resolveBuffer[k];
        LocalDomChg& locdomchg = resolvedDomainChanges[k];
        BeersInt i = reasonDomchg.valuePos;
        BeersInt col = locdomchg.domchg.column;
        if (locdomchg.domchg.boundtype == BeersBoundType::kLower) {
          double lb = locdomchg.domchg.boundval;
          double glb = reasonDomchg.baseBound;
          double relaxLb =
              double(((Mlower - (M - reasonDomchg.delta)) / vals[i]) + glb);
          if (!localdom.mipsolver->isColContinuous(col))
            relaxLb = std::ceil(relaxLb);

          if (relaxLb - lb >= -localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxLb;

          // only drop if the explanation stays valid without this entry
          if (relaxLb - glb <= localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mlower >= -localdom.feastol()) {
            // domain change can be fully removed from conflict
            BeersInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            // bound can be relaxed
            if (!localdom.walkBoundChain(locdomchg.pos, relaxLb, BeersInt{1}))
              return false;

            M += vals[i] * (static_cast<BeersCDouble>(relaxLb) - lb);
            // ++numRelaxed;
          }

          covered = double(M - Mlower);
          if (covered <= localdom.feastol()) break;
        } else {
          double ub = locdomchg.domchg.boundval;
          double gub = reasonDomchg.baseBound;
          double relaxUb =
              double(((Mlower - (M - reasonDomchg.delta)) / vals[i]) + gub);
          if (!localdom.mipsolver->isColContinuous(col))
            relaxUb = std::floor(relaxUb);

          if (relaxUb - ub <= localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxUb;

          // only drop if the explanation stays valid without this entry
          if (relaxUb - gub >= -localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mlower >= -localdom.feastol()) {
            // domain change can be fully removed from conflict
            BeersInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            // bound can be relaxed
            if (!localdom.walkBoundChain(locdomchg.pos, relaxUb, BeersInt{-1}))
              return false;

            M += vals[i] * (static_cast<BeersCDouble>(relaxUb) - ub);
            // ++numRelaxed;
          }

          covered = double(M - Mlower);
          if (covered <= localdom.feastol()) break;
        }
      }

      // if (numRelaxed + numDropped)
      //   printf("relaxed %d and dropped %d of %d resolved domain changes\n",
      //          (int)numRelaxed, (int)numDropped,
      //          (int)resolvedDomainChanges.size());

      assert(covered >= -localdom.mipsolver->mipdata_->feastol);
    }
  }
  return true;
}

bool BeersDomain::ConflictSet::explainInfeasibility() {
  switch (localdom.infeasible_reason.type) {
    case Reason::kUnknown:
    case Reason::kBranching:
      return false;
    case Reason::kConflictingBounds: {
      resolvedDomainChanges.clear();
      BeersInt conflictingBoundPos = localdom.infeasible_reason.index;
      BeersInt col = localdom.domchgstack_[conflictingBoundPos].column;

      resolvedDomainChanges.push_back(LocalDomChg{
          conflictingBoundPos, localdom.domchgstack_[conflictingBoundPos]});

      BeersInt otherBoundPos;
      if (localdom.domchgstack_[conflictingBoundPos].boundtype ==
          BeersBoundType::kLower) {
        double ub =
            localdom.getColUpperPos(col, conflictingBoundPos, otherBoundPos);
        assert(localdom.domchgstack_[conflictingBoundPos].boundval - ub >
               +localdom.mipsolver->mipdata_->feastol);
      } else {
        double lb =
            localdom.getColLowerPos(col, conflictingBoundPos, otherBoundPos);
        assert(localdom.domchgstack_[conflictingBoundPos].boundval - lb <
               -localdom.mipsolver->mipdata_->feastol);
      }
      if (otherBoundPos != -1)
        resolvedDomainChanges.push_back(
            LocalDomChg{otherBoundPos, localdom.domchgstack_[otherBoundPos]});
      return true;
    }
    case Reason::kCliqueTable:
      assert(false);
      return false;
    case Reason::kModelRowLower: {
      BeersInt rowIndex = localdom.infeasible_reason.index;

      // retrieve the matrix values of the cut
      BeersInt len;
      const BeersInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      double maxAct = globaldom.getMaxActivity(rowIndex);

      return explainInfeasibilityGeq(
          inds, vals, len, localdom.mipsolver->rowLower(rowIndex), maxAct);
    }
    case Reason::kModelRowUpper: {
      BeersInt rowIndex = localdom.infeasible_reason.index;

      // retrieve the matrix values of the cut
      BeersInt len;
      const BeersInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      double minAct = globaldom.getMinActivity(rowIndex);

      return explainInfeasibilityLeq(
          inds, vals, len, localdom.mipsolver->rowUpper(rowIndex), minAct);
    }
    case Reason::kObjective: {
      BeersInt len;
      const BeersInt* inds;
      const double* vals;
      double rhs;

      localdom.objProp_.getPropagationConstraint(localdom.infeasible_pos, vals,
                                                 inds, len, rhs);

      BeersInt ninfmin;
      BeersCDouble minAct;
      globaldom.computeMinActivity(0, len, inds, vals, ninfmin, minAct);
      // This case should only happen when a globally unbounded column is
      // bounded in the local domain, e.g., by a branching choice in some
      // heuristic.
      if (ninfmin > 0) return false;

      return explainInfeasibilityLeq(inds, vals, len, rhs, double(minAct));
    }
    default:
      assert(localdom.infeasible_reason.type >= 0);
      assert(localdom.infeasible_reason.type <
             BeersInt(localdom.cutpoolpropagation.size() +
                      localdom.conflictPoolPropagation.size()));

      if (localdom.infeasible_reason.type <
          (BeersInt)localdom.cutpoolpropagation.size()) {
        BeersInt cutpoolIndex = localdom.infeasible_reason.type;
        BeersInt cutIndex = localdom.infeasible_reason.index;

        // retrieve the matrix values of the cut
        BeersInt len;
        const BeersInt* inds;
        const double* vals;
        localdom.cutpoolpropagation[cutpoolIndex].cutpool->getCut(cutIndex, len,
                                                                  inds, vals);

        double minAct = globaldom.getMinCutActivity(
            *localdom.cutpoolpropagation[cutpoolIndex].cutpool, cutIndex);

        return explainInfeasibilityLeq(inds, vals, len,
                                       localdom.cutpoolpropagation[cutpoolIndex]
                                           .cutpool->getRhs()[cutIndex],
                                       minAct);
      } else {
        BeersInt conflictPoolIndex = localdom.infeasible_reason.type -
                                     localdom.cutpoolpropagation.size();
        BeersInt conflictIndex = localdom.infeasible_reason.index;

        if (localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictFlag_[conflictIndex] &
            8)
          return false;

        // retrieve the conflict entries
        auto conflictRange =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictRanges()[conflictIndex];
        const BeersDomainChange* conflict =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictEntryVector()
                .data() +
            conflictRange.first;
        BeersInt len = conflictRange.second - conflictRange.first;

        return explainInfeasibilityConflict(conflict, len);
      }
  }
}

bool BeersDomain::ConflictSet::explainInfeasibilityConflict(
    const BeersDomainChange* conflict, BeersInt len) {
  resolvedDomainChanges.clear();
  for (BeersInt i = 0; i < len; ++i) {
    if (globaldom.isActive(conflict[i])) continue;

    BeersInt pos;
    if (conflict[i].boundtype == BeersBoundType::kLower) {
      double lb = localdom.getColLowerPos(conflict[i].column,
                                          localdom.infeasible_pos, pos);
      if (pos == -1 || lb < conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, BeersInt{1}))
        return false;
    } else {
      double ub = localdom.getColUpperPos(conflict[i].column,
                                          localdom.infeasible_pos, pos);
      if (pos == -1 || ub > conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, BeersInt{-1}))
        return false;
    }

    resolvedDomainChanges.push_back(LocalDomChg{pos, conflict[i]});
  }

  return true;
}

bool BeersDomain::ConflictSet::explainInfeasibilityGeq(const BeersInt* inds,
                                                       const double* vals,
                                                       BeersInt len, double rhs,
                                                       double maxAct) {
  if (maxAct == kBeersInf || std::abs(maxAct) > kBeersInvMacheps) return false;

  BeersInt infeasible_pos = kBeersIInf;
  if (localdom.infeasible_) infeasible_pos = localdom.infeasible_pos;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  for (BeersInt i = 0; i < len; ++i) {
    BeersInt col = inds[i];

    ResolveCandidate cand;
    cand.valuePos = i;

    if (vals[i] > 0) {
      double ub = localdom.getColUpperPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_upper_[col];
      if (cand.baseBound <= ub || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (ub - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    } else {
      double lb = localdom.getColLowerPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_lower_[col];
      if (cand.baseBound >= lb || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (lb - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    }

    resolveBuffer.push_back(cand);
  }

  pdqsort(resolveBuffer.begin(), resolveBuffer.end());

  // compute the lower bound of M that is necessary
  double Mupper = rhs - std::max(10.0, std::fabs(rhs)) *
                            localdom.mipsolver->mipdata_->feastol;

  assert(reasonSideFrontier.empty());
  return resolveLinearGeq(maxAct, Mupper, vals);
}

bool BeersDomain::ConflictSet::explainInfeasibilityLeq(const BeersInt* inds,
                                                       const double* vals,
                                                       BeersInt len, double rhs,
                                                       double minAct) {
  if (minAct == -kBeersInf || std::abs(minAct) > kBeersInvMacheps) return false;

  BeersInt infeasible_pos = kBeersIInf;
  if (localdom.infeasible_) infeasible_pos = localdom.infeasible_pos;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  for (BeersInt i = 0; i < len; ++i) {
    BeersInt col = inds[i];

    ResolveCandidate cand;
    cand.valuePos = i;

    if (vals[i] > 0) {
      double lb = localdom.getColLowerPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_lower_[col];
      if (cand.baseBound >= lb || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (lb - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    } else {
      double ub = localdom.getColUpperPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_upper_[col];
      if (cand.baseBound <= ub || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (ub - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    }

    resolveBuffer.push_back(cand);
  }

  pdqsort(resolveBuffer.begin(), resolveBuffer.end());

  // compute the lower bound of M that is necessary
  double Mlower = rhs + std::max(10.0, std::fabs(rhs)) *
                            localdom.mipsolver->mipdata_->feastol;

  return resolveLinearLeq(minAct, Mlower, vals);
}

bool BeersDomain::ConflictSet::explainBoundChange(
    const std::set<LocalDomChg>& currentFrontier, LocalDomChg domchg) {
  switch (localdom.domchgreason_[domchg.pos].type) {
    case Reason::kUnknown:
    case Reason::kBranching:
    case Reason::kConflictingBounds:
      return false;
    case Reason::kCliqueTable: {
      BeersInt col = localdom.domchgreason_[domchg.pos].index >> 1;
      BeersInt val = localdom.domchgreason_[domchg.pos].index & 1;
      resolvedDomainChanges.clear();
      BeersInt boundPos;
      if (val) {
        assert(localdom.colLowerPos_[col] >= 0);
        assert(localdom.colLowerPos_[col] <
               (BeersInt)localdom.domchgstack_.size());

        localdom.getColLowerPos(col, domchg.pos, boundPos);
      } else {
        assert(localdom.colUpperPos_[col] >= 0);
        assert(localdom.colUpperPos_[col] <
               (BeersInt)localdom.domchgstack_.size());

        localdom.getColUpperPos(col, domchg.pos, boundPos);
      }

      if (boundPos != -1)
        resolvedDomainChanges.push_back(
            LocalDomChg{boundPos, localdom.domchgstack_[boundPos]});

      return true;
    }
    case Reason::kModelRowLower: {
      BeersInt rowIndex = localdom.domchgreason_[domchg.pos].index;

      // retrieve the matrix values of the cut
      BeersInt len;
      const BeersInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      double maxAct = globaldom.getMaxActivity(rowIndex);

      return explainBoundChangeGeq(currentFrontier, domchg, inds, vals, len,
                                   localdom.mipsolver->rowLower(rowIndex),
                                   maxAct);
    }
    case Reason::kModelRowUpper: {
      BeersInt rowIndex = localdom.domchgreason_[domchg.pos].index;

      // retrieve the matrix values of the cut
      BeersInt len;
      const BeersInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      double minAct = globaldom.getMinActivity(rowIndex);

      return explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len,
                                   localdom.mipsolver->rowUpper(rowIndex),
                                   minAct);
    }
    case Reason::kObjective: {
      BeersInt len;
      const BeersInt* inds;
      const double* vals;
      double rhs;

      localdom.objProp_.getPropagationConstraint(domchg.pos, vals, inds, len,
                                                 rhs, domchg.domchg.column);

      BeersInt ninfmin;
      BeersCDouble minAct;
      globaldom.computeMinActivity(0, len, inds, vals, ninfmin, minAct);
      // todo: treat case with a single infinite contribution
      if (ninfmin > 0) return false;

      return explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len,
                                   rhs, double(minAct));
    }
    default:
      assert(localdom.domchgreason_[domchg.pos].type >= 0);
      assert(localdom.domchgreason_[domchg.pos].type <
             (BeersInt)(localdom.cutpoolpropagation.size() +
                        localdom.conflictPoolPropagation.size()));
      if (localdom.domchgreason_[domchg.pos].type <
          (BeersInt)localdom.cutpoolpropagation.size()) {
        BeersInt cutpoolIndex = localdom.domchgreason_[domchg.pos].type;
        BeersInt cutIndex = localdom.domchgreason_[domchg.pos].index;

        // retrieve the matrix values of the cut
        BeersInt len;
        const BeersInt* inds;
        const double* vals;
        localdom.cutpoolpropagation[cutpoolIndex].cutpool->getCut(cutIndex, len,
                                                                  inds, vals);
        double minAct = globaldom.getMinCutActivity(
            *localdom.cutpoolpropagation[cutpoolIndex].cutpool, cutIndex);

        return explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len,
                                     localdom.cutpoolpropagation[cutpoolIndex]
                                         .cutpool->getRhs()[cutIndex],
                                     minAct);
      } else {
        BeersInt conflictPoolIndex = localdom.domchgreason_[domchg.pos].type -
                                     localdom.cutpoolpropagation.size();
        BeersInt conflictIndex = localdom.domchgreason_[domchg.pos].index;

        if (localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictFlag_[conflictIndex] &
            8)
          break;

        // retrieve the conflict entries
        auto conflictRange =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictRanges()[conflictIndex];
        const BeersDomainChange* conflict =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictEntryVector()
                .data() +
            conflictRange.first;
        BeersInt len = conflictRange.second - conflictRange.first;

        return explainBoundChangeConflict(domchg, conflict, len);
      }
  }

  return false;
}

bool BeersDomain::ConflictSet::explainBoundChangeConflict(
    const LocalDomChg& locdomchg, const BeersDomainChange* conflict,
    BeersInt len) {
  resolvedDomainChanges.clear();
  auto domchg = localdom.flip(locdomchg.domchg);
  bool foundDomchg = false;
  for (BeersInt i = 0; i < len; ++i) {
    if (!foundDomchg && conflict[i].column == domchg.column &&
        conflict[i].boundtype == domchg.boundtype) {
      if (conflict[i].boundtype == BeersBoundType::kLower) {
        if (conflict[i].boundval <= domchg.boundval) {
          foundDomchg = true;
          continue;
        }
      } else {
        if (conflict[i].boundval >= domchg.boundval) {
          foundDomchg = true;
          continue;
        }
      }
    }
    if (globaldom.isActive(conflict[i])) continue;

    BeersInt pos;
    if (conflict[i].boundtype == BeersBoundType::kLower) {
      double lb =
          localdom.getColLowerPos(conflict[i].column, locdomchg.pos - 1, pos);

      if (pos == -1 || lb < conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, BeersInt{1}))
        return false;
    } else {
      double ub =
          localdom.getColUpperPos(conflict[i].column, locdomchg.pos - 1, pos);

      if (pos == -1 || ub > conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, BeersInt{-1}))
        return false;
    }

    resolvedDomainChanges.push_back(
        LocalDomChg{pos, localdom.domchgstack_[pos]});
  }

  return foundDomchg;
}

void BeersDomain::ConflictSet::pushQueue(
    std::set<LocalDomChg>::iterator domchg) {
  resolveQueue.emplace_back(domchg);
  std::push_heap(
      resolveQueue.begin(), resolveQueue.end(),
      [](const std::set<LocalDomChg>::iterator& a,
         const std::set<LocalDomChg>::iterator& b) { return a->pos < b->pos; });
}

std::set<BeersDomain::ConflictSet::LocalDomChg>::iterator
BeersDomain::ConflictSet::popQueue() {
  assert(!resolveQueue.empty());
  std::pop_heap(
      resolveQueue.begin(), resolveQueue.end(),
      [](const std::set<LocalDomChg>::iterator& a,
         const std::set<LocalDomChg>::iterator& b) { return a->pos < b->pos; });
  std::set<LocalDomChg>::iterator elem = resolveQueue.back();
  resolveQueue.pop_back();
  return elem;
}

void BeersDomain::ConflictSet::clearQueue() { resolveQueue.clear(); }

BeersInt BeersDomain::ConflictSet::queueSize() const {
  return resolveQueue.size();
}

bool BeersDomain::ConflictSet::resolvable(BeersInt domChgPos) const {
  assert(domChgPos >= 0);
  assert(domChgPos < (BeersInt)localdom.domchgreason_.size());
  // printf("domchgPos: %d\n", domChgPos);
  // printf("stacksize: %ld\n", localdom.domchgreason_.size());
  switch (localdom.domchgreason_[domChgPos].type) {
    case Reason::kBranching:
    case Reason::kUnknown:
      return false;
    default:
      return true;
  }
}

BeersInt BeersDomain::ConflictSet::resolveDepth(std::set<LocalDomChg>& frontier,
                                                BeersInt depthLevel,
                                                BeersInt stopSize,
                                                BeersPseudocost& pseudocost,
                                                BeersInt minResolve,
                                                bool increaseConflictScore) {
  clearQueue();
  LocalDomChg startPos =
      LocalDomChg{depthLevel == 0 ? 0 : localdom.branchPos_[depthLevel - 1] + 1,
                  BeersDomainChange()};
  while (depthLevel < (BeersInt)localdom.branchPos_.size()) {
    BeersInt branchPos = localdom.branchPos_[depthLevel];
    if (localdom.domchgstack_[branchPos].boundval !=
        localdom.prevboundval_[branchPos].first)
      break;
    // printf("skipping redundant depth\n");
    ++depthLevel;
  }

  auto iterEnd =
      depthLevel == (BeersInt)localdom.branchPos_.size()
          ? frontier.end()
          : frontier.upper_bound(LocalDomChg{localdom.branchPos_[depthLevel],
                                             BeersDomainChange()});
  bool empty = true;
  for (auto it = frontier.lower_bound(startPos); it != iterEnd; ++it) {
    assert(it != frontier.end());
    empty = false;
    if (resolvable(it->pos)) pushQueue(it);
  }

  if (empty) return -1;

  BeersInt numResolved = 0;

  while (queueSize() > stopSize ||
         (queueSize() > 0 && numResolved < minResolve)) {
    std::set<LocalDomChg>::iterator pos = popQueue();
    if (!explainBoundChange(frontier, *pos)) continue;

    ++numResolved;
    frontier.erase(pos);
    for (const LocalDomChg& i : resolvedDomainChanges) {
      auto insertResult = insertIntoFrontier(frontier, i);
      if (insertResult.second) {
        if (increaseConflictScore) {
          if (localdom.domchgstack_[i.pos].boundtype == BeersBoundType::kLower)
            pseudocost.increaseConflictScoreUp(
                localdom.domchgstack_[i.pos].column);
          else
            pseudocost.increaseConflictScoreDown(
                localdom.domchgstack_[i.pos].column);
        }
        if (i.pos >= startPos.pos && resolvable(i.pos))
          pushQueue(insertResult.first);
      }
    }
  }

  return numResolved;
}

std::pair<std::set<BeersDomain::ConflictSet::LocalDomChg>::iterator, bool>
BeersDomain::ConflictSet::insertIntoFrontier(std::set<LocalDomChg>& frontier,
                                             const LocalDomChg& locdomchg) {
  // the frontier is ordered by stack position only, so if an entry for the
  // same position already exists, keep the stronger of the two relaxed bounds
  auto insertResult = frontier.insert(locdomchg);
  if (!insertResult.second) {
    double& bound = insertResult.first->domchg.boundval;
    if (locdomchg.domchg.boundtype == BeersBoundType::kLower)
      bound = std::max(bound, locdomchg.domchg.boundval);
    else
      bound = std::min(bound, locdomchg.domchg.boundval);
  }
  return insertResult;
}

BeersInt BeersDomain::ConflictSet::computeCuts(BeersInt depthLevel,
                                               BeersConflictPool& conflictPool,
                                               BeersPseudocost& pseudocost) {
  BeersInt numResolved = resolveDepth(
      reasonSideFrontier, depthLevel, 1, pseudocost,
      depthLevel == (BeersInt)localdom.branchPos_.size() ? 1 : 0, true);
  if (numResolved == -1) return -1;
  BeersInt numConflicts = 0;
  if (numResolved > 0) {
    // add conflict cut
    localdom.mipsolver->mipdata_->debugSolution.checkConflictReasonFrontier(
        reasonSideFrontier, localdom.domchgstack_);

    conflictPool.addConflictCut(localdom, reasonSideFrontier);
    ++numConflicts;
  }

  // if the queue size is 1 then we have a resolvable UIP that is not the
  // branch vertex
  if (queueSize() == 1) {
    LocalDomChg uip = *popQueue();
    clearQueue();

    // compute the UIP reconvergence cut
    reconvergenceFrontier.clear();
    reconvergenceFrontier.insert(uip);
    BeersInt numResolved =
        resolveDepth(reconvergenceFrontier, depthLevel, 0, pseudocost);

    if (numResolved > 0 && reconvergenceFrontier.count(uip) == 0) {
      localdom.mipsolver->mipdata_->debugSolution
          .checkConflictReconvergenceFrontier(reconvergenceFrontier, uip,
                                              localdom.domchgstack_);
      conflictPool.addReconvergenceCut(localdom, reconvergenceFrontier,
                                       uip.domchg);
      ++numConflicts;
    }
  }

  return numConflicts;
}

void BeersDomain::ConflictSet::conflictAnalysis(BeersConflictPool& conflictPool,
                                                BeersPseudocost& pseudocost) {
  resolvedDomainChanges.reserve(localdom.domchgstack_.size());

  if (!explainInfeasibility()) return;

  pseudocost.increaseConflictWeight();

  for (const LocalDomChg& locdomchg : resolvedDomainChanges) {
    if (locdomchg.domchg.boundtype == BeersBoundType::kLower) {
      pseudocost.increaseConflictScoreUp(locdomchg.domchg.column);
    } else {
      pseudocost.increaseConflictScoreDown(locdomchg.domchg.column);
    }
  }

  if (10 * resolvedDomainChanges.size() >
      1000 + 3 * localdom.mipsolver->mipdata_->integral_cols.size())
    return;

  for (const LocalDomChg& locdomchg : resolvedDomainChanges)
    insertIntoFrontier(reasonSideFrontier, locdomchg);

  localdom.mipsolver->mipdata_->debugSolution.checkConflictReasonFrontier(
      reasonSideFrontier, localdom.domchgstack_);

  BeersInt numConflicts = 0;
  BeersInt lastDepth = localdom.branchPos_.size();
  // printf("start conflict analysis\n");
  BeersInt currDepth;
  for (currDepth = lastDepth; currDepth >= 0; --currDepth) {
    if (currDepth > 0) {
      // skip redundant branching changes which are just added for symmetry
      // handling
      BeersInt branchpos = localdom.branchPos_[currDepth - 1];
      if (localdom.domchgstack_[branchpos].boundval ==
          localdom.prevboundval_[branchpos].first) {
        --lastDepth;
        continue;
      }
    }
    BeersInt numNewConflicts = computeCuts(currDepth, conflictPool, pseudocost);
    // if the depth level was empty, do not consider it
    if (numNewConflicts == -1) {
      --lastDepth;
      continue;
    }

    numConflicts += numNewConflicts;
    // if no conflict was found in the first non-empty depth level we stop here
    if (numConflicts == 0) break;
    // if no conflict was found in this depth level and all conflicts of the
    // first 5 non-empty depth levels are generated we stop here
    if (lastDepth - currDepth >= 4 && numNewConflicts == 0) break;
  }

  // if we stopped in the highest non-empty depth it means no conflicts where
  // added yet. We want to at least add the current conflict frontier as it
  // means the bound change leading to infeasibility was the last branching
  // itself and hence should have been propagated in the previous depth but was
  // not, e.g. because the threshold for an integral variable was not reached.
  if (currDepth == lastDepth)
    conflictPool.addConflictCut(localdom, reasonSideFrontier);
}

void BeersDomain::ConflictSet::conflictAnalysis(const BeersInt* proofinds,
                                                const double* proofvals,
                                                BeersInt prooflen,
                                                double proofrhs,
                                                BeersConflictPool& conflictPool,
                                                BeersPseudocost& pseudocost) {
  resolvedDomainChanges.reserve(localdom.domchgstack_.size());

  BeersInt ninfmin;
  BeersCDouble activitymin;
  globaldom.computeMinActivity(0, prooflen, proofinds, proofvals, ninfmin,
                               activitymin);
  if (ninfmin != 0) return;

  if (!explainInfeasibilityLeq(proofinds, proofvals, prooflen, proofrhs,
                               double(activitymin)))
    return;

  pseudocost.increaseConflictWeight();
  for (const LocalDomChg& locdomchg : resolvedDomainChanges) {
    if (locdomchg.domchg.boundtype == BeersBoundType::kLower)
      pseudocost.increaseConflictScoreUp(locdomchg.domchg.column);
    else
      pseudocost.increaseConflictScoreDown(locdomchg.domchg.column);
  }

  if (10 * resolvedDomainChanges.size() >
      1000 + 3 * localdom.mipsolver->mipdata_->integral_cols.size())
    return;

  reasonSideFrontier.insert(resolvedDomainChanges.begin(),
                            resolvedDomainChanges.end());

  assert(resolvedDomainChanges.size() == reasonSideFrontier.size());

  localdom.mipsolver->mipdata_->debugSolution.checkConflictReasonFrontier(
      reasonSideFrontier, localdom.domchgstack_);

  BeersInt numConflicts = 0;
  BeersInt lastDepth = localdom.branchPos_.size();
  BeersInt currDepth;
  for (currDepth = lastDepth; currDepth >= 0; --currDepth) {
    if (currDepth > 0) {
      // skip redundant branching changes which are just added for symmetry
      // handling
      BeersInt branchpos = localdom.branchPos_[currDepth - 1];
      if (localdom.domchgstack_[branchpos].boundval ==
          localdom.prevboundval_[branchpos].first) {
        --lastDepth;
        continue;
      }
    }
    BeersInt numNewConflicts = computeCuts(currDepth, conflictPool, pseudocost);
    // if the depth level was empty, do not consider it
    if (numNewConflicts == -1) {
      --lastDepth;
      continue;
    }

    numConflicts += numNewConflicts;
    // if no conflict was found in the first non-empty depth level we stop here
    if (numConflicts == 0) break;
    // if no conflict was found in this depth level and all conflicts of the
    // first 5 non-empty depth levels are generated we stop here
    if (lastDepth - currDepth >= 4 && numNewConflicts == 0) break;
  }

  // if we stopped in the highest non-empty depth it means no conflicts where
  // added yet. We want to at least add the current conflict frontier as it
  // means the bound change leading to infeasibility was the last branching
  // itself and hence should have been propagated in the previous depth but was
  // not, e.g. because the threshold for an integral variable was not reached.
  if (currDepth == lastDepth)
    conflictPool.addConflictCut(localdom, reasonSideFrontier);
}
