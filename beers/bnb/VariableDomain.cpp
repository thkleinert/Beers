// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsDomain.cpp; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/bnb/VariableDomain.h"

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
#include "mip/HighsConflictPool.h"
#include "mip/HighsCutPool.h"
#include "beers/bnb/CutSafety.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/util/env_flag.hpp"
#include "beers/bnb/PropagationPreTests.h"

#if defined(__GNUC__) || defined(__clang__)
#define BEERS_FORCE_INLINE inline __attribute__((always_inline))
#else
#define BEERS_FORCE_INLINE inline
#endif

using namespace beers::bnb;

#ifndef NDEBUG
// Whether to recompute the row activity or the objective's lower bound just
// updated from scratch and compare.  That reads `length` entries, and on
// dense rows a check of every update makes a solve many times slower.  So a
// check is paid off by the updates after it, kEntriesPerUpdate entries each,
// before the thread checks its next update: short rows are checked often,
// long ones seldom, and the cost per update is bounded on every model.  An
// error usually stays in the incremental value for a while, so a later check
// of the row can still find it; a recomputation or a backtrack can remove it
// first.
static bool scratchCheckDue(size_t length) {
  constexpr int64_t kEntriesPerUpdate = 2;
  static thread_local int64_t unpaid = 0;
  if (unpaid > 0) {
    unpaid -= kEntriesPerUpdate;
    return false;
  }
  unpaid = static_cast<int64_t>(length);
  return true;
}

// The incremental activity update and computeMin/MaxActivity sum the same row
// in different orders, so they agree only to ROUNDING -- not to an absolute
// tolerance.  Comparing them against feastol works while activities are
// O(1..1e6), but the bilevel KKT models append dense SD aggregate rows whose
// activities reach ~1e10, and there one ulp of the HighsCDouble compensation
// word already exceeds feastol: the assert then fires on a difference whose
// RELATIVE size is ~1e-16 (measured on general20-20-20-20-20-2: hi words
// identical, lo words 5.8e-06 vs 2.1e-06 against an activity of 4.3e10).
// Scale the tolerance by the activity magnitude, as the rest of the MIP code
// does for activity comparisons.
static bool debugActivitiesAgree(const HighsCDouble& incremental,
                                 const HighsCDouble& recomputed,
                                 double feastol) {
  const double diff = std::fabs(double(incremental - recomputed));
  return diff <= feastol * std::max(1.0, std::fabs(double(recomputed)));
}
#endif

HighsCDouble computeDelta(double val, double oldbound, double newbound,
                          double inf, HighsInt& numinfs) {
  if (oldbound == inf) {
    --numinfs;
    return static_cast<HighsCDouble>(newbound) * val;
  } else if (newbound == inf) {
    ++numinfs;
    return static_cast<HighsCDouble>(-oldbound) * val;
  } else {
    return (static_cast<HighsCDouble>(newbound) -
            static_cast<HighsCDouble>(oldbound)) *
           val;
  }
}

// computeDelta for one column's bound move, with the parts that do not depend
// on the matrix entry evaluated once: the case split on the infinite bounds
// and the HighsCDouble bound difference.  Per entry it does what
// computeDelta's branch does -- the same counter step and the same product
// base * val -- so every delta is bitwise computeDelta's.
namespace {
struct BoundMoveDelta {
  int step;  // change of the row's infinite-contribution counter
  HighsCDouble base;
  BoundMoveDelta(double oldbound, double newbound, double inf) {
    if (oldbound == inf) {
      step = -1;
      base = static_cast<HighsCDouble>(newbound);
    } else if (newbound == inf) {
      step = 1;
      base = static_cast<HighsCDouble>(-oldbound);
    } else {
      step = 0;
      base = static_cast<HighsCDouble>(newbound) -
             static_cast<HighsCDouble>(oldbound);
    }
  }
  HighsCDouble operator()(double val, HighsInt& numinfs) const {
    numinfs += step;
    return base * val;
  }
};
}  // namespace

VariableDomain::VariableDomain(BranchAndBound& mipsolver) : mipsolver(&mipsolver) {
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

void VariableDomain::addCutpool(HighsCutPool& cutpool) {
  HighsInt cutpoolindex = cutpoolpropagation.size();
  cutpoolpropagation.emplace_back(cutpoolindex, this, cutpool);
}

void VariableDomain::addConflictPool(HighsConflictPool& conflictPool) {
  HighsInt conflictPoolIndex = conflictPoolPropagation.size();
  conflictPoolPropagation.emplace_back(conflictPoolIndex, this, conflictPool);
}

void VariableDomain::ConflictPoolPropagation::linkWatchedLiteral(
    HighsInt linkPos) {
  assert(watchedLiterals_[linkPos].domchg.column != -1);
  HighsInt& head =
      watchedLiterals_[linkPos].domchg.boundtype == HighsBoundType::kLower
          ? colLowerWatched_[watchedLiterals_[linkPos].domchg.column]
          : colUpperWatched_[watchedLiterals_[linkPos].domchg.column];

  watchedLiterals_[linkPos].prev = -1;
  watchedLiterals_[linkPos].next = head;
  if (head != -1) watchedLiterals_[head].prev = linkPos;
  head = linkPos;
}

void VariableDomain::ConflictPoolPropagation::unlinkWatchedLiteral(
    HighsInt linkPos) {
  if (watchedLiterals_[linkPos].domchg.column == -1) return;

  HighsInt& head =
      watchedLiterals_[linkPos].domchg.boundtype == HighsBoundType::kLower
          ? colLowerWatched_[watchedLiterals_[linkPos].domchg.column]
          : colUpperWatched_[watchedLiterals_[linkPos].domchg.column];
  watchedLiterals_[linkPos].domchg.column = -1;
  HighsInt prev = watchedLiterals_[linkPos].prev;
  HighsInt next = watchedLiterals_[linkPos].next;
  if (prev != -1)
    watchedLiterals_[prev].next = next;
  else
    head = next;

  if (next != -1) watchedLiterals_[next].prev = prev;
}

VariableDomain::ConflictPoolPropagation::ConflictPoolPropagation(
    HighsInt conflictpoolindex, VariableDomain* domain,
    HighsConflictPool& conflictpool_)
    : conflictpoolindex(conflictpoolindex),
      domain(domain),
      conflictpool_(&conflictpool_) {
  colLowerWatched_.resize(domain->mipsolver->numCol(), -1);
  colUpperWatched_.resize(domain->mipsolver->numCol(), -1);
  conflictpool_.addPropagationDomain(this);
  // The pool can already hold conflicts when the domain registers, for
  // example when the global domain is rebuilt after a restart.  Watch them as
  // if they had been added after the registration.
  const std::vector<std::pair<HighsInt, HighsInt>>& ranges =
      conflictpool_.getConflictRanges();
  for (HighsInt conflict = 0; conflict != HighsInt(ranges.size()); ++conflict)
    if (ranges[conflict].first != -1) conflictAdded(conflict);
}

VariableDomain::ConflictPoolPropagation::ConflictPoolPropagation(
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

VariableDomain::ConflictPoolPropagation&
VariableDomain::ConflictPoolPropagation::operator=(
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

VariableDomain::ConflictPoolPropagation::~ConflictPoolPropagation() {
  conflictpool_->removePropagationDomain(this);
}

void VariableDomain::ConflictPoolPropagation::conflictDeleted(HighsInt conflict) {
  assert(conflict < static_cast<HighsInt>(conflictFlag_.size()));
  conflictFlag_[conflict] |= 8;
  unlinkWatchedLiteral(2 * conflict);
  unlinkWatchedLiteral(2 * conflict + 1);
}

void VariableDomain::ConflictPoolPropagation::conflictAdded(HighsInt conflict) {
  HighsInt start = conflictpool_->getConflictRanges()[conflict].first;
  HighsInt end = conflictpool_->getConflictRanges()[conflict].second;
  const std::vector<DomainChange>& conflictEntries =
      conflictpool_->getConflictEntryVector();

  if (HighsInt(conflictFlag_.size()) <= conflict) {
    watchedLiterals_.resize(2 * conflict + 2);
    conflictFlag_.resize(conflict + 1);
  }

  HighsInt numWatched = 0;
  for (HighsInt i = start; i != end; ++i) {
    if (domain->isActive(conflictEntries[i])) continue;
    HighsInt watchPos = 2 * conflict + numWatched;
    watchedLiterals_[watchPos].domchg = conflictEntries[i];
    linkWatchedLiteral(watchPos);
    if (++numWatched == 2) break;
  }
  switch (numWatched) {
    case 0: {
      std::array<std::pair<HighsInt, HighsInt>, 2> latestActive;
      HighsInt numActive = 0;
      for (HighsInt i = start; i != end; ++i) {
        HighsInt pos = conflictEntries[i].boundtype == HighsBoundType::kLower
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
      for (HighsInt i = 0; i < numActive; ++i) {
        HighsInt watchPos = 2 * conflict + i;
        watchedLiterals_[watchPos].domchg =
            conflictEntries[latestActive[i].second];
        linkWatchedLiteral(watchPos);
      }
      break;
    }
    case 1: {
      HighsInt latestActive = -1;
      HighsInt latestPos = -1;

      for (HighsInt i = start; i != end; ++i) {
        // the inactive literal is already watched, so only consider the active
        // ones
        if (!domain->isActive(conflictEntries[i])) continue;
        HighsInt pos = conflictEntries[i].boundtype == HighsBoundType::kLower
                           ? domain->colLowerPos_[conflictEntries[i].column]
                           : domain->colUpperPos_[conflictEntries[i].column];
        if (pos > latestPos) {
          latestActive = i;
          latestPos = pos;
        }
      }
      if (latestActive != -1) {
        HighsInt watchPos = 2 * conflict + 1;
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

void VariableDomain::ConflictPoolPropagation::markPropagateConflict(
    HighsInt conflict) {
  if (conflictFlag_[conflict] < 2) {
    propagateConflictInds_.push_back(conflict);
    conflictFlag_[conflict] |= 4;
  }
}

void VariableDomain::ConflictPoolPropagation::updateActivityLbChange(
    HighsInt col, double oldbound, double newbound) {
  assert(!domain->infeasible_);

  for (HighsInt i = colLowerWatched_[col]; i != -1;
       i = watchedLiterals_[i].next) {
    HighsInt conflict = i >> 1;

    const DomainChange& domchg = watchedLiterals_[i].domchg;
    uint8_t numInactiveDelta =
        (domchg.boundval > newbound) - (domchg.boundval > oldbound);
    if (numInactiveDelta != 0) {
      conflictFlag_[conflict] += numInactiveDelta;
      markPropagateConflict(conflict);
    }
  }
}

void VariableDomain::ConflictPoolPropagation::updateActivityUbChange(
    HighsInt col, double oldbound, double newbound) {
  assert(!domain->infeasible_);

  for (HighsInt i = colUpperWatched_[col]; i != -1;
       i = watchedLiterals_[i].next) {
    HighsInt conflict = i >> 1;

    const DomainChange& domchg = watchedLiterals_[i].domchg;
    uint8_t numInactiveDelta =
        (domchg.boundval < newbound) - (domchg.boundval < oldbound);
    if (numInactiveDelta != 0) {
      conflictFlag_[conflict] += numInactiveDelta;
      markPropagateConflict(conflict);
    }
  }
}

void VariableDomain::ConflictPoolPropagation::propagateConflict(
    HighsInt conflict) {
  // remove propagate flag, but keep watched and deleted information
  conflictFlag_[conflict] &= (3 | 8);
  // if two inactive literals are watched or conflict has been deleted skip
  if (conflictFlag_[conflict] >= 2) return;

  if (domain->infeasible_) return;

  const std::vector<DomainChange>& entries =
      conflictpool_->getConflictEntryVector();
  HighsInt start = conflictpool_->getConflictRanges()[conflict].first;
  if (start == -1) {
    unlinkWatchedLiteral(2 * conflict);
    unlinkWatchedLiteral(2 * conflict + 1);
    return;
  }
  HighsInt end = conflictpool_->getConflictRanges()[conflict].second;

  WatchedLiteral* watched = watchedLiterals_.data() + 2 * conflict;

  std::array<HighsInt, 2> inactive;
  uint8_t numInactive = 0;
  for (HighsInt i = start; i != end; ++i) {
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
      DomainChange domchg = domain->flip(entries[inactive[0]]);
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

VariableDomain::CutpoolPropagation::CutpoolPropagation(HighsInt cutpoolindex,
                                                    VariableDomain* domain,
                                                    HighsCutPool& cutpool_)
    : cutpoolindex(cutpoolindex), domain(domain), cutpool(&cutpool_) {
  cutpool->addPropagationDomain(this);
  // The pool can already hold cuts when the domain registers, for example
  // when the global domain is rebuilt after presolve returned a restart's cuts
  // to the pool.  Take them up as if they had been added after the
  // registration; without that the activity arrays miss them.
  const HighsDynamicRowMatrix& matrix = cutpool->getMatrix();
  for (HighsInt cut = 0; cut != matrix.getNumRows(); ++cut)
    if (matrix.getRowStart(cut) != -1)
      cutAdded(cut, matrix.columnsLinked(cut));
}

VariableDomain::CutpoolPropagation::CutpoolPropagation(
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

VariableDomain::CutpoolPropagation& VariableDomain::CutpoolPropagation::operator=(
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

VariableDomain::CutpoolPropagation::~CutpoolPropagation() {
  cutpool->removePropagationDomain(this);
}

void VariableDomain::CutpoolPropagation::recomputeCapacityThreshold(HighsInt cut) {
  HighsInt start = cutpool->getMatrix().getRowStart(cut);
  HighsInt end = cutpool->getMatrix().getRowEnd(cut);
  const HighsInt* arindex = cutpool->getMatrix().getARindex();
  const double* arvalue = cutpool->getMatrix().getARvalue();
  capacityThreshold_[cut] = -domain->feastol();
  for (HighsInt i = start; i < end; ++i) {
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

void VariableDomain::CutpoolPropagation::cutAdded(HighsInt cut, bool propagate) {
  if (!propagate) {
    if (domain != &domain->mipsolver->mipdata_->getDomain()) return;
    HighsInt start = cutpool->getMatrix().getRowStart(cut);
    HighsInt end = cutpool->getMatrix().getRowEnd(cut);
    const HighsInt* arindex = cutpool->getMatrix().getARindex();
    const double* arvalue = cutpool->getMatrix().getARvalue();

    if (HighsInt(activitycuts_.size()) <= cut) {
      activitycuts_.resize(cut + 1);
      activitycutsinf_.resize(cut + 1);
      propagatecutflags_.resize(cut + 1, 2);
      capacityThreshold_.resize(cut + 1);
    }

    propagatecutflags_[cut] &= ~uint8_t{2};
    domain->computeMinActivity(start, end, arindex, arvalue,
                               activitycutsinf_[cut], activitycuts_[cut]);
  } else {
    HighsInt start = cutpool->getMatrix().getRowStart(cut);
    HighsInt end = cutpool->getMatrix().getRowEnd(cut);
    const HighsInt* arindex = cutpool->getMatrix().getARindex();
    const double* arvalue = cutpool->getMatrix().getARvalue();

    if (HighsInt(activitycuts_.size()) <= cut) {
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

void VariableDomain::CutpoolPropagation::cutDeleted(
    HighsInt cut, bool deletedOnlyForPropagation) {
  if (deletedOnlyForPropagation &&
      domain == &domain->mipsolver->mipdata_->getDomain()) {
    assert(domain->branchPos_.empty());
    return;
  }

  if (cut < (HighsInt)propagatecutflags_.size()) propagatecutflags_[cut] |= 2;
}

void VariableDomain::CutpoolPropagation::markPropagateCut(HighsInt cut) {
  if (!propagatecutflags_[cut] &&
      (activitycutsinf_[cut] == 1 ||
       (cutpool->getRhs()[cut] - double(activitycuts_[cut]) <=
        capacityThreshold_[cut]))) {
    propagatecutinds_.push_back(cut);
    propagatecutflags_[cut] |= 1;
  }
}

void VariableDomain::CutpoolPropagation::updateActivityLbChange(
    HighsInt col, double oldbound, double newbound, bool threshold,
    bool activity, bool infeasdomain) {
  if (!infeasdomain) assert(!domain->infeasible_);

  if (newbound < oldbound && threshold) {
    cutpool->getMatrix().forEachNegativeColumnEntry(
        col, [&](HighsInt row, double val) {
          domain->updateThresholdLbChange(col, newbound, val,
                                          capacityThreshold_[row]);
          return true;
        });
  }

  if (!activity) return;

  if (!infeasdomain) {
    cutpool->getMatrix().forEachPositiveColumnEntry(
        col, [&](HighsInt row, double val) {
          assert(val > 0);
          HighsCDouble deltamin = computeDelta(
              val, oldbound, newbound, -kHighsInf, activitycutsinf_[row]);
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
        col, [&](HighsInt row, double val) {
          assert(val > 0);
          activitycuts_[row] += computeDelta(val, oldbound, newbound,
                                             -kHighsInf, activitycutsinf_[row]);

          if (domain->infeasible_reason.index == row &&
              domain->infeasible_reason.type == cutpoolindex)
            return false;

          return true;
        });
  }
}

void VariableDomain::CutpoolPropagation::updateActivityUbChange(
    HighsInt col, double oldbound, double newbound, bool threshold,
    bool activity, bool infeasdomain) {
  if (!infeasdomain) assert(!domain->infeasible_);

  if (newbound > oldbound && threshold) {
    cutpool->getMatrix().forEachPositiveColumnEntry(
        col, [&](HighsInt row, double val) {
          domain->updateThresholdUbChange(col, newbound, val,
                                          capacityThreshold_[row]);
          return true;
        });
  }

  if (!activity) return;

  if (!infeasdomain) {
    cutpool->getMatrix().forEachNegativeColumnEntry(
        col, [&](HighsInt row, double val) {
          assert(val < 0);
          HighsCDouble deltamin = computeDelta(
              val, oldbound, newbound, kHighsInf, activitycutsinf_[row]);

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
        col, [&](HighsInt row, double val) {
          assert(val < 0);
          activitycuts_[row] += computeDelta(val, oldbound, newbound, kHighsInf,
                                             activitycutsinf_[row]);

          if (domain->infeasible_reason.index == row &&
              domain->infeasible_reason.type == cutpoolindex)
            return false;

          return true;
        });
  }
}

namespace highs {
template <>
struct RbTreeTraits<
    VariableDomain::ObjectivePropagation::ObjectiveContributionTree> {
  using KeyType = std::pair<double, HighsInt>;
  using LinkType = HighsInt;
};
}  // namespace highs

class VariableDomain::ObjectivePropagation::ObjectiveContributionTree
    : public highs::CacheMinRbTree<ObjectiveContributionTree> {
  std::vector<ObjectiveContribution>& nodes;

 public:
  ObjectiveContributionTree(ObjectivePropagation* objProp, HighsInt partition)
      : highs::CacheMinRbTree<ObjectiveContributionTree>(
            objProp->contributionPartitionSets[partition].first,
            objProp->contributionPartitionSets[partition].second),
        nodes(objProp->objectiveLowerContributions) {}

  highs::RbTreeLinks<HighsInt>& getRbTreeLinks(HighsInt node) {
    return nodes[node].links;
  }

  const highs::RbTreeLinks<HighsInt>& getRbTreeLinks(HighsInt node) const {
    return nodes[node].links;
  }

  std::pair<double, HighsInt> getKey(HighsInt node) const {
    return std::make_pair(-nodes[node].contribution, nodes[node].col);
  }
};

VariableDomain::ObjectivePropagation::ObjectivePropagation(VariableDomain* domain)
    : domain(domain),
      objFunc(&domain->mipsolver->mipdata_->objectiveFunction),
      cost(domain->mipsolver->model_->col_cost_.data()) {
  const auto& objNonzeros = objFunc->getObjectiveNonzeros();
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();

  HighsInt numPartitions = objFunc->getNumCliquePartitions();

  if (numPartitions != 0) {
    propagationConsBuffer = objFunc->getObjectiveValuesPacked();
    partitionCliqueData.resize(objFunc->getNumCliquePartitions());
  }

  isPropagated = false;
  capacityThreshold = kHighsInf;
  objectiveLower = 0.0;
  numInfObjLower = 0;
  objectiveLowerContributions.resize(partitionStarts[numPartitions]);
  contributionPartitionSets.resize(numPartitions,
                                   std::make_pair(HighsInt{-1}, HighsInt{-1}));

  // for each clique partition first set up all columns as contributing with
  // their largest possible value and then remove the largest contribution of
  // each clique partition. For these columns we do not need to check for finite
  // bounds as they must be binary. We do not assume, however, that they must be
  // unfixed but could be fixed to 0 or 1. We maintain a heap that fulfills the
  // invariant that the largest column may be not fixed to its value with the
  // larger contribution.
  for (HighsInt i = 0; i < numPartitions; ++i) {
    ObjectiveContributionTree contributionTree(this, i);
    partitionCliqueData[i].rhs = 1;
    for (HighsInt j = partitionStarts[i]; j < partitionStarts[i + 1]; ++j) {
      HighsInt col = objNonzeros[j];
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

    HighsInt worstPos = contributionTree.first();
    if (worstPos != -1)
      objectiveLower -= objectiveLowerContributions[worstPos].contribution;
  }

  // add contribution of remaining objective nonzeros
  const HighsInt numObjNz = objNonzeros.size();
  for (HighsInt i = partitionStarts[numPartitions]; i < numObjNz; ++i) {
    HighsInt col = objNonzeros[i];
    if (cost[col] > 0.0) {
      if (domain->col_lower_[col] == -kHighsInf)
        ++numInfObjLower;
      else
        objectiveLower +=
            static_cast<HighsCDouble>(domain->col_lower_[col]) * cost[col];
    } else {
      if (domain->col_upper_[col] == kHighsInf)
        ++numInfObjLower;
      else
        objectiveLower +=
            static_cast<HighsCDouble>(domain->col_upper_[col]) * cost[col];
    }
  }

  recomputeCapacityThreshold();
  debugCheckObjectiveLower();
}

void VariableDomain::ObjectivePropagation::getPropagationConstraint(
    HighsInt domchgStackSize, const double*& vals, const HighsInt*& inds,
    HighsInt& len, double& rhs, HighsInt domchgCol) {
  const HighsInt numPartitions = objFunc->getNumCliquePartitions();
  inds = objFunc->getObjectiveNonzeros().data();
  len = objFunc->getObjectiveNonzeros().size();
  if (numPartitions == 0) {
    vals = objFunc->getObjectiveValuesPacked().data();
    rhs = domain->mipsolver->mipdata_->upper_limit;
    return;
  }
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();

  HighsCDouble tmpRhs = domain->mipsolver->mipdata_->upper_limit;
  for (HighsInt i = 0; i < numPartitions; ++i) {
    HighsInt start = partitionStarts[i];
    HighsInt end = partitionStarts[i + 1];
    double largest = 0.0;
    for (HighsInt j = start; j < end; ++j) {
      HighsInt c = inds[j];
      HighsInt pos;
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

    tmpRhs += static_cast<HighsCDouble>(largest) * partitionCliqueData[i].rhs;
    if (partitionCliqueData[i].multiplier != largest) {
      partitionCliqueData[i].multiplier = largest;
      const auto& packedObjVals = objFunc->getObjectiveValuesPacked();
      for (HighsInt j = start; j < end; ++j)
        propagationConsBuffer[j] =
            packedObjVals[j] - std::copysign(largest, packedObjVals[j]);
    }
  }

  vals = propagationConsBuffer.data();
  rhs = double(tmpRhs);
}

void VariableDomain::ObjectivePropagation::recomputeCapacityThreshold() {
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();
  HighsInt numPartitions = objFunc->getNumCliquePartitions();

  capacityThreshold = -domain->feastol();
  for (HighsInt i = 0; i < numPartitions; ++i) {
    ObjectiveContributionTree contributionTree(this, i);
    HighsInt worstPos = contributionTree.first();
    if (worstPos == -1) continue;
    if (domain->isFixed(objectiveLowerContributions[worstPos].col)) continue;

    double contribution = objectiveLowerContributions[worstPos].contribution;
    HighsInt bestPos = contributionTree.last();
    if (bestPos != worstPos)
      contribution -= objectiveLowerContributions[bestPos].contribution;

    capacityThreshold =
        std::max(capacityThreshold, contribution * (1.0 - domain->feastol()));
  }

  const auto& objNonzeros = objFunc->getObjectiveNonzeros();
  const HighsInt numObjNzs = objNonzeros.size();
  for (HighsInt i = partitionStarts[numPartitions]; i < numObjNzs; ++i) {
    HighsInt col = objNonzeros[i];

    capacityThreshold = std::max(
        capacityThreshold,
        std::fabs(cost[col]) *
            domain->boundRange(domain->col_upper_[col], domain->col_lower_[col],
                       domain->feastol(), domain->variableType(col)));
  }
}

void VariableDomain::ObjectivePropagation::updateActivityLbChange(
    HighsInt col, double oldbound, double newbound) {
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

  HighsInt partitionPos = objFunc->getColCliquePartition(col);
  if (partitionPos == -1) {
    if (oldbound == -kHighsInf)
      --numInfObjLower;
    else
      objectiveLower -= static_cast<HighsCDouble>(oldbound) * cost[col];

    if (newbound == -kHighsInf)
      ++numInfObjLower;
    else
      objectiveLower += static_cast<HighsCDouble>(newbound) * cost[col];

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
      HighsInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      HighsInt currFirst = contributionTree.first();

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
        HighsInt bestPos = contributionTree.last();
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

      HighsInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      bool wasFirst = contributionTree.first() == partitionPos;
      if (wasFirst)
        objectiveLower +=
            objectiveLowerContributions[partitionPos].contribution;

      contributionTree.unlink(partitionPos);

      if (wasFirst) {
        HighsInt newWorst = contributionTree.first();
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

void VariableDomain::ObjectivePropagation::updateActivityUbChange(
    HighsInt col, double oldbound, double newbound) {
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

  HighsInt partitionPos = objFunc->getColCliquePartition(col);
  if (partitionPos == -1) {
    if (oldbound == kHighsInf)
      --numInfObjLower;
    else
      objectiveLower -= static_cast<HighsCDouble>(oldbound) * cost[col];

    if (newbound == kHighsInf)
      ++numInfObjLower;
    else
      objectiveLower += static_cast<HighsCDouble>(newbound) * cost[col];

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
      HighsInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      HighsInt currFirst = contributionTree.first();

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
        HighsInt bestPos = contributionTree.last();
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
      HighsInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      bool wasFirst = contributionTree.first() == partitionPos;
      if (wasFirst)
        objectiveLower +=
            objectiveLowerContributions[partitionPos].contribution;

      contributionTree.unlink(partitionPos);

      if (wasFirst) {
        HighsInt newWorst = contributionTree.first();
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

bool VariableDomain::ObjectivePropagation::shouldBePropagated() const {
  if (isPropagated) return false;
  if (numInfObjLower > 1) return false;
  if (domain->infeasible_) return false;
  double upperLimit = domain->mipsolver->mipdata_->upper_limit;
  if (upperLimit == kHighsInf) return false;
  if (upperLimit - double(objectiveLower) > capacityThreshold) return false;

  return true;
}

void VariableDomain::ObjectivePropagation::debugCheckObjectiveLower() const {
#ifndef NDEBUG
  if (domain->infeasible_ ||
      !scratchCheckDue(objFunc->getObjectiveNonzeros().size()))
    return;
  HighsCDouble lowerFromScratch = 0.0;
  HighsInt numInf = 0;
  const HighsInt numPartitions = objFunc->getNumCliquePartitions();
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();
  const auto& objNonzeros = objFunc->getObjectiveNonzeros();

  const HighsInt numObjNzs = objNonzeros.size();
  for (HighsInt i = 0; i < numPartitions; ++i) {
    HighsInt start = partitionStarts[i];
    HighsInt end = partitionStarts[i + 1];
    double largest = 0.0;
    for (HighsInt j = start; j < end; ++j) {
      HighsInt c = objNonzeros[j];
      if (cost[c] > 0) {
        lowerFromScratch += cost[c];

        if (domain->col_lower_[c] < 1) largest = std::max(largest, cost[c]);
      } else {
        if (domain->col_upper_[c] > 0) largest = std::max(largest, -cost[c]);
      }
    }
    lowerFromScratch -= largest;
  }

  for (HighsInt i = partitionStarts[numPartitions]; i < numObjNzs; ++i) {
    HighsInt col = objNonzeros[i];
    if (cost[col] > 0) {
      if (domain->col_lower_[col] > -kHighsInf)
        lowerFromScratch +=
            static_cast<HighsCDouble>(domain->col_lower_[col]) * cost[col];
      else
        ++numInf;
    } else {
      if (domain->col_upper_[col] < kHighsInf)
        lowerFromScratch +=
            static_cast<HighsCDouble>(domain->col_upper_[col]) * cost[col];
      else
        ++numInf;
    }
  }
  assert(std::fabs(double(lowerFromScratch - objectiveLower)) <=
         domain->feastol());
  assert(numInf == numInfObjLower);
#endif
}

void VariableDomain::ObjectivePropagation::propagate() {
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

  HighsCDouble capacity = upperLimit - objectiveLower;
  if (numInfObjLower == 1) {
    // Scan non-binary columns for infinite bound contribution until the one
    // column that contributes with an infinite bound is found which is the only
    // column that can be propagated
    HighsInt numCol = objNonzeros.size();
    for (HighsInt i = objFunc->getNumBinariesInObjective(); i < numCol; ++i) {
      HighsInt col = objNonzeros[i];
      if ((cost[col] > 0 && domain->col_lower_[col] != -kHighsInf) ||
          (cost[col] < 0 && domain->col_upper_[col] != kHighsInf))
        continue;
      domain->checkChangeBound(
          cost[col] > 0 ? HighsBoundType::kUpper : HighsBoundType::kLower, col,
          capacity / cost[col], Reason::objective());
      break;
    }
  } else {
    HighsInt numPartitions = objFunc->getNumCliquePartitions();
    while (true) {
      HighsInt numBoundChanges = 0;
      for (HighsInt i = 0; i < numPartitions; ++i) {
        ObjectiveContributionTree contributionTree(this, i);
        HighsInt worst = contributionTree.first();
        if (worst == -1) continue;

        double contribution = objectiveLowerContributions[worst].contribution;

        HighsInt secondWorst = contributionTree.successor(worst);
        if (secondWorst != -1)
          contribution -= objectiveLowerContributions[secondWorst].contribution;

        // the upper limit already uses a tolerance, so we can do a hard cutoff
        if (contribution > capacity) {
          HighsInt col = objectiveLowerContributions[worst].col;
          if (cost[col] > 0) {
            if (domain->col_upper_[col] > 0.0) {
              numBoundChanges++;
              domain->changeBound(HighsBoundType::kUpper, col, 0.0,
                                  Reason::objective());
              if (domain->infeasible_) break;
            }
          } else {
            if (domain->col_lower_[col] < 1.0) {
              numBoundChanges++;
              domain->changeBound(HighsBoundType::kLower, col, 1.0,
                                  Reason::objective());
              if (domain->infeasible_) break;
            }
          }
        } else if (secondWorst != -1) {
          // it might be that we can the column with the lowest possible
          // contribution to its bound value that yields the highest objective
          // contribution.
          HighsInt best = contributionTree.last();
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
              HighsInt col = objectiveLowerContributions[best].col;
              if (cost[col] > 0) {
                assert(domain->col_lower_[col] < 1.0);
                numBoundChanges++;
                domain->changeBound(HighsBoundType::kLower, col, 1.0,
                                    Reason::objective());
                if (domain->infeasible_) break;
              } else {
                assert(domain->col_upper_[col] > 0.0);
                numBoundChanges++;
                domain->changeBound(HighsBoundType::kUpper, col, 0.0,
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

      const HighsInt numObjNzs = objNonzeros.size();
      for (HighsInt i = objFunc->getCliquePartitionStarts()[numPartitions];
           i < numObjNzs; ++i) {
        HighsInt col = objNonzeros[i];

        if (cost[col] > 0) {
          if (domain->checkChangeBound(
                  HighsBoundType::kUpper, col,
                  (capacity +
                   static_cast<HighsCDouble>(domain->col_lower_[col]) *
                       cost[col]) /
                      cost[col],
                  Reason::objective()))
            numBoundChanges++;
        } else {
          if (domain->checkChangeBound(
                  HighsBoundType::kLower, col,
                  (capacity +
                   static_cast<HighsCDouble>(domain->col_upper_[col]) *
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

void VariableDomain::computeMinActivity(HighsInt start, HighsInt end,
                                     const HighsInt* ARindex,
                                     const double* ARvalue, HighsInt& ninfmin,
                                     HighsCDouble& activitymin) const {
  if (infeasible_) {
    activitymin = 0.0;
    ninfmin = 0;
    for (HighsInt j = start; j != end; ++j) {
      HighsInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      HighsInt tmp;
      double lb = getColLowerPos(col, infeasible_pos - 1, tmp);
      double ub = getColUpperPos(col, infeasible_pos - 1, tmp);
      HighsCDouble contributionmin = activityContributionMin(val, lb, ub);

      if (contributionmin == -kHighsInf)
        ++ninfmin;
      else
        activitymin += contributionmin;
    }

  } else {
    activitymin = 0.0;
    ninfmin = 0;
    for (HighsInt j = start; j != end; ++j) {
      HighsInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      HighsCDouble contributionmin =
          activityContributionMin(val, col_lower_[col], col_upper_[col]);

      if (contributionmin == -kHighsInf)
        ++ninfmin;
      else
        activitymin += contributionmin;
    }
  }
  activitymin.renormalize();
}

void VariableDomain::computeMaxActivity(HighsInt start, HighsInt end,
                                     const HighsInt* ARindex,
                                     const double* ARvalue, HighsInt& ninfmax,
                                     HighsCDouble& activitymax) const {
  if (infeasible_) {
    activitymax = 0.0;
    ninfmax = 0;
    for (HighsInt j = start; j != end; ++j) {
      HighsInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      HighsInt tmp;
      double lb = getColLowerPos(col, infeasible_pos - 1, tmp);
      double ub = getColUpperPos(col, infeasible_pos - 1, tmp);
      HighsCDouble contributionmin = activityContributionMax(val, lb, ub);

      if (contributionmin == kHighsInf)
        ++ninfmax;
      else
        activitymax += contributionmin;
    }
  } else {
    activitymax = 0.0;
    ninfmax = 0;
    for (HighsInt j = start; j != end; ++j) {
      HighsInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      HighsCDouble contributionmin =
          activityContributionMax(val, col_lower_[col], col_upper_[col]);

      if (contributionmin == kHighsInf)
        ++ninfmax;
      else
        activitymax += contributionmin;
    }
  }
  activitymax.renormalize();
}

double VariableDomain::adjustedUb(HighsInt col, HighsCDouble boundVal,
                               bool& accept) const {
  double bound;

  if (mipsolver->isColIntegral(col)) {
    bound = static_cast<double>(floor(boundVal + mipsolver->mipdata_->feastol));
    accept = bound < col_upper_[col] &&
             col_upper_[col] - bound >
                 1000.0 * mipsolver->mipdata_->feastol * std::fabs(bound);
  } else {
    // A bound that crosses the lower bound by rounding closes the domain at
    // it.  A bound just above stays: moved down to the lower bound it would
    // cut off points, by the coefficient of the column in its other rows.
    bound = double(boundVal);
    if (bound < col_lower_[col] &&
        bound >= col_lower_[col] - mipsolver->mipdata_->epsilon)
      bound = col_lower_[col];
    if (col_upper_[col] == kHighsInf)
      accept = true;
    else if (bound + 1000.0 * mipsolver->mipdata_->feastol < col_upper_[col]) {
      double relativeImprove = col_upper_[col] - bound;
      if (col_lower_[col] != -kHighsInf)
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

double VariableDomain::adjustedLb(HighsInt col, HighsCDouble boundVal,
                               bool& accept) const {
  double bound;

  if (mipsolver->isColIntegral(col)) {
    bound = static_cast<double>(ceil(boundVal - mipsolver->mipdata_->feastol));
    accept = bound > col_lower_[col] &&
             bound - col_lower_[col] >
                 1000.0 * mipsolver->mipdata_->feastol * std::fabs(bound);
  } else {
    // moved outward only, as in adjustedUb
    bound = double(boundVal);
    if (bound > col_upper_[col] &&
        bound <= col_upper_[col] + mipsolver->mipdata_->epsilon)
      bound = col_upper_[col];
    if (col_lower_[col] == -kHighsInf)
      accept = true;
    else if (bound - 1000.0 * mipsolver->mipdata_->feastol > col_lower_[col]) {
      double relativeImprove = bound - col_lower_[col];
      if (col_upper_[col] != kHighsInf)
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

namespace {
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

HighsInt VariableDomain::propagateRowUpper(const HighsInt* Rindex,
                                        const double* Rvalue, HighsInt Rlen,
                                        double Rupper,
                                        const HighsCDouble& minactivity,
                                        HighsInt ninfmin,
                                        DomainChange* boundchgs,
                                        double* capacity) const {
  assert(std::isfinite(double(minactivity)));
  if (ninfmin > 1) return 0;
  const double captol = mipsolver->mipdata_->feastol;
  double cap = -captol;
  HighsInt numchgs = 0;
  const PropRowSkip skipmode =
      ninfmin == 0 ? propRowSkipMode() : PropRowSkip::kOff;
  // The one-infinity side's pre-test (shadowed with the range pre-test).
  const PropRowSkip infskipmode =
      ninfmin == 1 ? propRowSkipMode() : PropRowSkip::kOff;
  const double skipslack = Rupper - double(minactivity);
  const double skiprowmargin =
      kPropRowSkipRel * (std::fabs(Rupper) + std::fabs(double(minactivity)));
  const double skipeps = mipsolver->mipdata_->epsilon;
  for (HighsInt i = 0; i != Rlen; ++i) {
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
    const HighsInt numchgsbefore = numchgs;
    HighsCDouble minresact;
    HighsCDouble actcontribution = activityContributionMin(
        Rvalue[i], col_lower_[Rindex[i]], col_upper_[Rindex[i]]);
    bool infskiptest = false;
    if (ninfmin == 1) {
      if (actcontribution != -kHighsInf) continue;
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

    HighsCDouble boundVal = (Rupper - minresact) / Rvalue[i];
    if (std::fabs(double(boundVal) * kHighsTiny) > mipsolver->mipdata_->feastol)
      continue;

    if (Rvalue[i] > 0) {
      bool accept;

      double bound = adjustedUb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], HighsBoundType::kUpper};

    } else {
      bool accept;

      double bound = adjustedLb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], HighsBoundType::kLower};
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

HighsInt VariableDomain::propagateRowLower(const HighsInt* Rindex,
                                        const double* Rvalue, HighsInt Rlen,
                                        double Rlower,
                                        const HighsCDouble& maxactivity,
                                        HighsInt ninfmax,
                                        DomainChange* boundchgs,
                                        double* capacity) const {
  assert(std::isfinite(double(maxactivity)));
  if (ninfmax > 1) return 0;
  const double captol = mipsolver->mipdata_->feastol;
  double cap = -captol;
  HighsInt numchgs = 0;
  const PropRowSkip skipmode =
      ninfmax == 0 ? propRowSkipMode() : PropRowSkip::kOff;
  // The one-infinity side's pre-test (shadowed with the range pre-test).
  const PropRowSkip infskipmode =
      ninfmax == 1 ? propRowSkipMode() : PropRowSkip::kOff;
  const double skipslack = double(maxactivity) - Rlower;
  const double skiprowmargin =
      kPropRowSkipRel * (std::fabs(Rlower) + std::fabs(double(maxactivity)));
  const double skipeps = mipsolver->mipdata_->epsilon;
  for (HighsInt i = 0; i != Rlen; ++i) {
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
    const HighsInt numchgsbefore = numchgs;
    HighsCDouble maxresact;
    HighsCDouble actcontribution = activityContributionMax(
        Rvalue[i], col_lower_[Rindex[i]], col_upper_[Rindex[i]]);
    bool infskiptest = false;
    if (ninfmax == 1) {
      if (actcontribution != kHighsInf) continue;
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

    HighsCDouble boundVal = (Rlower - maxresact) / Rvalue[i];
    if (std::fabs(double(boundVal) * kHighsTiny) > mipsolver->mipdata_->feastol)
      continue;

    if (Rvalue[i] < 0) {
      bool accept;

      double bound = adjustedUb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], HighsBoundType::kUpper};
    } else {
      bool accept;

      double bound = adjustedLb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], HighsBoundType::kLower};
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

// markPropagate's test for a row whose queue flag is clear.  The activity
// updates check the flag before they ask, so their per-entry loops call this
// directly; it is forced inline there (as a call it was 9-11 % of the probe's
// apply + undo on the OR cells).  The row is queued when either side can
// propagate; both tests only read the row's state, so evaluating the side the
// update moved first (kMinActivityMoved: the upper side, which reads the
// minimal activity, else the lower side) and stopping at the first true one
// gives the same answer and the same queue.
template <bool kMinActivityMoved>
BEERS_FORCE_INLINE void VariableDomain::markPropagateUnqueued(
    HighsInt row) {
  // Use node-local row bounds (equal to the model bounds unless row-active
  // branching tightened this row) so a tightened row keeps re-propagating.
  const double rowlower = row_lower_[row];
  const double rowupper = row_upper_[row];
  const double feastol = mipsolver->mipdata_->feastol;
  auto proplower = [&]() {
    return !rowLowerRedundant(row, rowlower, feastol) &&
           (activitymaxinf_[row] == 1 ||
            (double(activitymax_[row]) - rowlower) <= capacityThreshold_[row]);
  };
  auto propupper = [&]() {
    return !rowUpperRedundant(row, rowupper, feastol) &&
           (activitymininf_[row] == 1 ||
            (rowupper - double(activitymin_[row])) <= capacityThreshold_[row]);
  };

  if (kMinActivityMoved ? (propupper() || proplower())
                        : (proplower() || propupper())) {
    propagateinds_.push_back(row);
    propagateflags_[row] = 1;
  }
}

void VariableDomain::updateThresholdLbChange(HighsInt col, double newbound,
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

void VariableDomain::updateThresholdUbChange(HighsInt col, double newbound,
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

void VariableDomain::updateActivityLbChange(HighsInt col, double oldbound,
                                         double newbound) {
  auto mip = mipsolver->model_;
  HighsInt start = mip->a_matrix_.start_[col];
  HighsInt end = mip->a_matrix_.start_[col + 1];
  prop_work_ += end - start;

  assert(!infeasible_);

  if (objProp_.isActive() && objProp_.hasCost(col)) {
    objProp_.updateActivityLbChange(col, oldbound, newbound);
    if (infeasible_) return;
  }

  const BoundMoveDelta movedelta(oldbound, newbound, -kHighsInf);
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

  for (HighsInt i = start; i != end; ++i) {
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
      // literals produced zero deductions.
      const HighsInt ninf_before_a = activitymininf_[mip->a_matrix_.index_[i]];
      HighsCDouble deltamin = movedelta(
          mip->a_matrix_.value_[i], activitymininf_[mip->a_matrix_.index_[i]]);
      activitymin_[mip->a_matrix_.index_[i]] += deltamin;

#ifndef NDEBUG
      if (scratchCheckDue(
              mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1] -
              mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]])) {
        HighsInt tmpinf;
        HighsCDouble tmpminact;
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
          mip->row_lower_[mip->a_matrix_.index_[i]] != -kHighsInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] == kHighsInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamin <= 0 &&
          activitymininf_[mip->a_matrix_.index_[i]] >= ninf_before_a) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (rowUpperInfeasible(mip->a_matrix_.index_[i],
                             row_upper_[mip->a_matrix_.index_[i]],
                             mipsolver->mipdata_->feastol)) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowUpper(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymininf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          row_upper_[mip->a_matrix_.index_[i]] != kHighsInf)
        markPropagateUnqueued<true>(mip->a_matrix_.index_[i]);
    } else {
      // Infinity-removal mark: see updateActivityLbChange's first branch.
      const HighsInt ninf_before_b = activitymaxinf_[mip->a_matrix_.index_[i]];
      HighsCDouble deltamax = movedelta(
          mip->a_matrix_.value_[i], activitymaxinf_[mip->a_matrix_.index_[i]]);
      activitymax_[mip->a_matrix_.index_[i]] += deltamax;

#ifndef NDEBUG
      if (scratchCheckDue(
              mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1] -
              mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]])) {
        HighsInt tmpinf;
        HighsCDouble tmpmaxact;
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
          mip->row_lower_[mip->a_matrix_.index_[i]] == -kHighsInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] != kHighsInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamax >= 0 &&
          activitymaxinf_[mip->a_matrix_.index_[i]] >= ninf_before_b) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (rowLowerInfeasible(mip->a_matrix_.index_[i],
                             row_lower_[mip->a_matrix_.index_[i]],
                             mipsolver->mipdata_->feastol)) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowLower(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymaxinf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          row_lower_[mip->a_matrix_.index_[i]] != -kHighsInf)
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
    HighsInt infeascutpool = -1;
    const HighsInt ncutpoolprop =
        static_cast<HighsInt>(cutpoolpropagation.size());
    for (HighsInt i = 0; i != ncutpoolprop; ++i) {
      if (!infeasible_) {
        cutpoolpropagation[i].updateActivityLbChange(col, oldbound, newbound,
                                                     true, true, infeasible_);
        if (infeasible_) infeascutpool = i;
      } else {
        cutpoolpropagation[i].updateActivityLbChange(col, oldbound, newbound,
                                                     true, false, infeasible_);
      }
    }
    for (HighsInt i = 0; i < infeascutpool; ++i) {
      cutpoolpropagation[i].updateActivityLbChange(col, oldbound, newbound,
                                                   false, true, infeasible_);
    }
  }

  if (infeasible_) {
    std::swap(oldbound, newbound);
    for (HighsInt i = start; i != end; ++i) {
      if (mip->a_matrix_.value_[i] > 0) {
        activitymin_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         -kHighsInf, activitymininf_[mip->a_matrix_.index_[i]]);
      } else {
        activitymax_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         -kHighsInf, activitymaxinf_[mip->a_matrix_.index_[i]]);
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

void VariableDomain::updateActivityUbChange(HighsInt col, double oldbound,
                                         double newbound) {
  auto mip = mipsolver->model_;
  HighsInt start = mip->a_matrix_.start_[col];
  HighsInt end = mip->a_matrix_.start_[col + 1];
  prop_work_ += end - start;

  assert(!infeasible_);

  if (objProp_.isActive() && objProp_.hasCost(col)) {
    objProp_.updateActivityUbChange(col, oldbound, newbound);
    if (infeasible_) return;
  }

  const BoundMoveDelta movedelta(oldbound, newbound, kHighsInf);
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

  for (HighsInt i = start; i != end; ++i) {
    if (mip->a_matrix_.value_[i] > 0) {
      // Infinity-removal mark: see updateActivityLbChange's first branch.
      const HighsInt ninf_before_c = activitymaxinf_[mip->a_matrix_.index_[i]];
      HighsCDouble deltamax = movedelta(
          mip->a_matrix_.value_[i], activitymaxinf_[mip->a_matrix_.index_[i]]);
      activitymax_[mip->a_matrix_.index_[i]] += deltamax;

#ifndef NDEBUG
      if (scratchCheckDue(
              mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1] -
              mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]])) {
        HighsInt tmpinf;
        HighsCDouble tmpmaxact;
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
          mip->row_lower_[mip->a_matrix_.index_[i]] == -kHighsInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] != kHighsInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamax >= 0 &&
          activitymaxinf_[mip->a_matrix_.index_[i]] >= ninf_before_c) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (rowLowerInfeasible(mip->a_matrix_.index_[i],
                             row_lower_[mip->a_matrix_.index_[i]],
                             mipsolver->mipdata_->feastol)) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowLower(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymaxinf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          row_lower_[mip->a_matrix_.index_[i]] != -kHighsInf) {
        markPropagateUnqueued<false>(mip->a_matrix_.index_[i]);
      }
    } else {
      // Infinity-removal mark: see updateActivityLbChange's first branch.
      const HighsInt ninf_before_d = activitymininf_[mip->a_matrix_.index_[i]];
      HighsCDouble deltamin = movedelta(
          mip->a_matrix_.value_[i], activitymininf_[mip->a_matrix_.index_[i]]);
      activitymin_[mip->a_matrix_.index_[i]] += deltamin;

#ifndef NDEBUG
      if (scratchCheckDue(
              mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1] -
              mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]])) {
        HighsInt tmpinf;
        HighsCDouble tmpminact;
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
          mip->row_lower_[mip->a_matrix_.index_[i]] != -kHighsInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] == kHighsInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamin <= 0 &&
          activitymininf_[mip->a_matrix_.index_[i]] >= ninf_before_d) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (rowUpperInfeasible(mip->a_matrix_.index_[i],
                             row_upper_[mip->a_matrix_.index_[i]],
                             mipsolver->mipdata_->feastol)) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowUpper(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymininf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          row_upper_[mip->a_matrix_.index_[i]] != kHighsInf) {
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
    HighsInt infeascutpool = -1;
    const HighsInt ncutpoolprop =
        static_cast<HighsInt>(cutpoolpropagation.size());
    for (HighsInt i = 0; i != ncutpoolprop; ++i) {
      if (!infeasible_) {
        cutpoolpropagation[i].updateActivityUbChange(col, oldbound, newbound,
                                                     true, true, infeasible_);
        if (infeasible_) infeascutpool = i;
      } else {
        cutpoolpropagation[i].updateActivityUbChange(col, oldbound, newbound,
                                                     true, false, infeasible_);
      }
    }
    for (HighsInt i = 0; i < infeascutpool; ++i) {
      cutpoolpropagation[i].updateActivityUbChange(col, oldbound, newbound,
                                                   false, true, infeasible_);
    }
  }

  if (infeasible_) {
    std::swap(oldbound, newbound);
    for (HighsInt i = start; i != end; ++i) {
      if (mip->a_matrix_.value_[i] > 0) {
        activitymax_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         kHighsInf, activitymaxinf_[mip->a_matrix_.index_[i]]);
      } else {
        activitymin_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         kHighsInf, activitymininf_[mip->a_matrix_.index_[i]]);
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

void VariableDomain::recomputeCapacityThreshold(HighsInt row) {
  HighsInt start = mipsolver->mipdata_->ARstart_[row];
  HighsInt end = mipsolver->mipdata_->ARstart_[row + 1];

  capacityThreshold_[row] = -feastol();
  for (HighsInt i = start; i < end; ++i) {
    HighsInt col = mipsolver->mipdata_->ARindex_[i];

    if (col_upper_[col] == col_lower_[col]) continue;

    double threshold = std::fabs(mipsolver->mipdata_->ARvalue_[i]) *
                       boundRange(col_upper_[col], col_lower_[col], feastol(),
                                  variableType(col));

    capacityThreshold_[row] =
        std::max({capacityThreshold_[row], threshold, feastol()});
  }
}

void VariableDomain::updateRedundantRows(HighsInt row) {
  if (!isRedundantRow(row)) {
    // row that was found to be redundant should not be non-redundant
    assert(redundantRows_.find(row) == nullptr);
    return;
  }
  // row is redundant
  redundantRows_.insert(row);
}

double VariableDomain::getRedundantRowValue(HighsInt row) const {
  if (mipsolver->rowLower(row) != -kHighsInf) {
    assert(mipsolver->rowUpper(row) == kHighsInf);
    return static_cast<double>(activitymin_[row] - mipsolver->rowLower(row));
  } else {
    assert(mipsolver->rowUpper(row) != kHighsInf);
    return static_cast<double>(activitymax_[row] - mipsolver->rowUpper(row));
  }
}

// The model's sides. The callers (updateRedundantRows under
// recordRedundantRows_, and the presolve enumeration) run on the presolve
// global domain, which holds no row pins, and the test must match
// getRedundantRowValue, which reads the model's sides.
bool VariableDomain::isRedundantRow(HighsInt row) const {
  const double tol = feastol();
  return rowLowerRedundant(row, mipsolver->rowLower(row), tol) &&
         rowUpperRedundant(row, mipsolver->rowUpper(row), tol);
}

void VariableDomain::markPropagateCut(Reason reason) {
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
             reason.type < HighsInt(cutpoolpropagation.size() +
                                    conflictPoolPropagation.size()));
      if (reason.type < (HighsInt)cutpoolpropagation.size())
        cutpoolpropagation[reason.type].markPropagateCut(reason.index);
      else
        conflictPoolPropagation[reason.type - cutpoolpropagation.size()]
            .markPropagateConflict(reason.index);
  }
}

void VariableDomain::markPropagate(HighsInt row) {
  if (!propagateflags_[row]) markPropagateUnqueued<false>(row);
}

void VariableDomain::computeRowActivities() {
  // Re-seed the five row-indexed vectors below from the model, not just resize
  // them.  This is the domain's de-facto "the model changed" hook, and it
  // covers the domain's row-indexed state:
  //
  //   * row_lower_/row_upper_ are snapshotted ONCE in the constructor.
  //     runSetup rounds integral rows' bounds AFTER that snapshot
  //     (ceil/floor at BranchAndBoundData.cpp), so without the re-seed the
  //     domain would keep the looser un-rounded values and propagate with
  //     them, feeding stale bounds into the node LP via
  //     LpRelaxation::resetToGlobalDomain.
  //     REACHABLE ON THE PRESOLVE-OFF PATH ONLY.  With presolve on, Presolver
  //     rounds integral rows' sides itself during implied-integrality
  //     detection and setupDomainPropagation rebuilds the domain from that
  //     model, so runSetup's rounding finds nothing left to round.  Measured:
  //     over 23 curated bilevel instances and 4 plain MIPs, 63 calls, ZERO
  //     with any differing row bound; the synthetic fractional-RHS MIP differs
  //     on 5/5 rows only under --presolve off.
  //   * rowLowerPos_/rowUpperPos_/changedrowsflags_ are sized in the
  //     constructor, so if numRow grew between the last full domain rebuild
  //     and here, propagate() would read row_upper_[i] past the end.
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
  // reproducible (sizes matched numCol/numRow at all 63 calls); left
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

  for (HighsInt i = 0; i != mipsolver->numRow(); ++i) {
    HighsInt start = mipsolver->mipdata_->ARstart_[i];
    HighsInt end = mipsolver->mipdata_->ARstart_[i + 1];

    computeMinActivity(start, end, mipsolver->mipdata_->ARindex_.data(),
                       mipsolver->mipdata_->ARvalue_.data(), activitymininf_[i],
                       activitymin_[i]);
    computeMaxActivity(start, end, mipsolver->mipdata_->ARindex_.data(),
                       mipsolver->mipdata_->ARvalue_.data(), activitymaxinf_[i],
                       activitymax_[i]);

    recomputeCapacityThreshold(i);

    if ((activitymininf_[i] <= 1 && mipsolver->rowUpper(i) != kHighsInf) ||
        (activitymaxinf_[i] <= 1 && mipsolver->rowLower(i) != -kHighsInf)) {
      markPropagate(i);
      // propagateflags_[i] = 1;
      // propagateinds_.push_back(i);
    }
  }
}

double VariableDomain::doChangeBound(const DomainChange& boundchg,
                                  bool complmarks) {
  if (boundchg.isRow) return doChangeRowBound(boundchg, complmarks);

  double oldbound;

  if (boundchg.boundtype == HighsBoundType::kLower) {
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
    complQueue_.markCol(boundchg.column);
    complQueue_.markRowPairsForCol(boundchg.column);
  }

  return oldbound;
}

void VariableDomain::changeRowBound(DomainChange boundchg, Reason reason) {
  // Row-active branching: tighten a node-local row bound (boundchg.column is a
  // row index).  Mirrors the column path but on row_lower_/row_upper_, without
  // the column-only clique/binary/debug machinery.
  const HighsInt row = boundchg.column;
  assert(row >= 0 && row < (HighsInt)row_upper_.size());

  HighsInt prevPos;
  if (boundchg.boundtype == HighsBoundType::kLower) {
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

  assert(prevPos < (HighsInt)domchgstack_.size());

  // Mirror the column path (see changeBound below): the debug solution has to
  // be told about row-typed changes too.  changeBound delegates here and
  // returns, so without this call NO row change was ever reported -- the
  // instrument could evaluate them (DebugSolution::rowActivity) but was never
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

void VariableDomain::changeBound(DomainChange boundchg, Reason reason) {
  if (tl_probe_side_thread && this == &mipsolver->mipdata_->getDomain())
    probeSideThreadHit("global domain bound change");
  if (boundchg.isRow) {
    changeRowBound(boundchg, reason);
    return;
  }
  assert(boundchg.column >= 0);
  assert(boundchg.column < (HighsInt)col_upper_.size());
  // assert(infeasible_ == 0);
  // if (reason.type == Reason::kObjective) {
  //   if (!mipsolver->submip)
  //     printf("objective propagator changed %s bound of column %d to %g\n",
  //            boundchg.boundtype == HighsBoundType::kLower ? "lower" :
  //            "upper", boundchg.column, boundchg.boundval);
  // }

  HighsInt prevPos;
  if (boundchg.boundtype == HighsBoundType::kLower) {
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

  assert(prevPos < (HighsInt)domchgstack_.size());

  bool binary = isBinary(boundchg.column);

  double oldbound = doChangeBound(boundchg);

  pushDomchgFlags(prevPos, reason.type == Reason::kBranching);
  prevboundval_.emplace_back(oldbound, prevPos);
  domchgstack_.push_back(boundchg);
  domchgreason_.push_back(reason);

  if (!binary || infeasible_ || !isFixed(boundchg.column)) return;
  // The consequences of a fixed binary (cliques, implications) call
  // changeBound again, so a chain of implications recurses as deep as it is
  // long.  Past kMaxImplicationDepth nested calls a fixed binary is queued
  // instead, and the call at that depth applies the queued binaries'
  // consequences in a loop before it returns.
  constexpr HighsInt kMaxImplicationDepth = 256;
  if (implicationDepth_ == kMaxImplicationDepth) {
    pendingImplications_.push_back(boundchg.column);
    return;
  }
  const bool atMaxImplicationDepth =
      ++implicationDepth_ == kMaxImplicationDepth;
  HighsInt implicationCol = boundchg.column;
  while (true) {
    mipsolver->mipdata_->cliquetable.addImplications(
        *this, implicationCol, col_lower_[implicationCol] > 0.5);
    if (!infeasible_) {
      mipsolver->mipdata_->implications.applyImplications(
          *this, implicationCol, col_lower_[implicationCol] > 0.5);
    }
    if (!atMaxImplicationDepth || pendingImplications_.empty() || infeasible_)
      break;
    implicationCol = pendingImplications_.back();
    pendingImplications_.pop_back();
  }
  if (atMaxImplicationDepth) pendingImplications_.clear();
  --implicationDepth_;
}

bool VariableDomain::checkChangeBound(HighsBoundType boundtype, HighsInt col,
                                   HighsCDouble boundval, Reason reason) {
  if (std::abs(static_cast<double>(boundval * kHighsTiny)) > feastol())
    return false;
  bool accept;
  double bound = boundtype == HighsBoundType::kLower
                     ? adjustedLb(col, boundval, accept)
                     : adjustedUb(col, boundval, accept);
  if (!accept) return false;
  changeBound(boundtype, col, bound, reason);
  return true;
}

void VariableDomain::setDomainChangeStack(
    const std::vector<DomainChange>& domchgstack) {
  infeasible_ = false;
  mipsolver->mipdata_->debugSolution.resetDomain(*this);

  if (!domchgstack_.empty())
    for (const DomainChange& domchg : domchgstack_) posSlot(domchg) = -1;

  prevboundval_.clear();
  domchgstack_.clear();
  stackFloor_ = 0;
  stackWatchPos_ = -1;
  complQueue_.stackCleared();
  anchoredRowsInvalidate();
  domchgreason_.clear();
  domchgflags_.clear();
  branchPos_.clear();
  HighsInt stacksize = domchgstack.size();
  for (HighsInt k = 0; k != stacksize; ++k) {
    if (domchgstack[k].boundtype == HighsBoundType::kLower &&
        domchgstack[k].boundval <= curLower(domchgstack[k]))
      continue;
    if (domchgstack[k].boundtype == HighsBoundType::kUpper &&
        domchgstack[k].boundval >= curUpper(domchgstack[k]))
      continue;

    changeBound(domchgstack[k], Reason::unspecified());

    if (infeasible_) break;
  }
}

void VariableDomain::setDomainChangeStack(
    const std::vector<DomainChange>& domchgstack,
    const std::vector<HighsInt>& branchingPositions) {
  infeasible_ = false;
  mipsolver->mipdata_->debugSolution.resetDomain(*this);
  const bool noSymmetry = !mipsolver->mipdata_->detectSymmetries;

  if (!domchgstack_.empty())
    for (const DomainChange& domchg : domchgstack_) posSlot(domchg) = -1;

  prevboundval_.clear();
  domchgstack_.clear();
  stackFloor_ = 0;
  stackWatchPos_ = -1;
  complQueue_.stackCleared();
  anchoredRowsInvalidate();
  domchgreason_.clear();
  domchgflags_.clear();
  branchPos_.clear();
  HighsInt stacksize = domchgstack.size();
  HighsInt k = 0;
  for (HighsInt branchPos : branchingPositions) {
    for (; k < branchPos; ++k) {
      if (domchgstack[k].boundtype == HighsBoundType::kLower &&
          domchgstack[k].boundval <= curLower(domchgstack[k]))
        continue;
      if (domchgstack[k].boundtype == HighsBoundType::kUpper &&
          domchgstack[k].boundval >= curUpper(domchgstack[k]))
        continue;

      changeBound(domchgstack[k], Reason::unspecified());
      if (!infeasible_) propagate();
      if (infeasible_) return;
    }

    if (k == stacksize) return;

    // A redundant branching change is dropped only while symmetry handling
    // is off.  With symmetry on, the stabilizers are computed from the
    // columns marked as branched, so a branching change keeps its mark even
    // when the global domain or a local change (such as a propagation that
    // set the same bound earlier on the stack) already implies it; dropping
    // it would let orbital reasoning use a group that is not valid at the
    // node.  detectSymmetries is false on every model with pairs
    // (bilevelRulesOutSymmetry) and once detection found no generator.
    if (noSymmetry) {
      if (domchgstack[k].boundtype == HighsBoundType::kLower) {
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

    if (domchgstack[k].boundtype == HighsBoundType::kLower &&
        domchgstack[k].boundval <= curLower(domchgstack[k]))
      continue;
    if (domchgstack[k].boundtype == HighsBoundType::kUpper &&
        domchgstack[k].boundval >= curUpper(domchgstack[k]))
      continue;

    changeBound(domchgstack[k], Reason::unspecified());
    if (!infeasible_) propagate();
    if (infeasible_) break;
  }
}

void VariableDomain::backtrackToGlobal() {
  HighsInt k = HighsInt(domchgstack_.size()) - 1;
  bool old_infeasible = infeasible_;
  Reason old_reason = infeasible_reason;

  if (infeasible_ && infeasible_pos == HighsInt(domchgstack_.size())) {
    assert(old_infeasible);
    assert(k == HighsInt(domchgstack_.size()) - 1);
    infeasible_ = false;
    infeasible_reason = Reason::unspecified();
  }

  while (k >= 0) {
    double prevbound = prevboundval_[k].first;
    HighsInt prevpos = prevboundval_[k].second;
    assert(prevpos < k);

    mipsolver->mipdata_->debugSolution.boundChangeRemoved(*this,
                                                          domchgstack_[k]);

    {
      HighsInt& slot = posSlot(domchgstack_[k]);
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
      assert(k == HighsInt(domchgstack_.size()) - 1);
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

  HighsInt numreason = domchgreason_.size();
  for (HighsInt i = k + 1; i < numreason; ++i)
    markPropagateCut(domchgreason_[i]);

  domchgstack_.clear();

  stackFloor_ = 0;
  stackWatchPos_ = -1;
  complQueue_.stackCleared();
  anchoredRowsInvalidate();
  prevboundval_.clear();
  domchgreason_.clear();
  domchgflags_.clear();
  branchPos_.clear();
}

DomainChange VariableDomain::backtrack() {
  HighsInt k = HighsInt(domchgstack_.size()) - 1;
  bool old_infeasible = infeasible_;
  Reason old_reason = infeasible_reason;

  if (infeasible_ && infeasible_pos == HighsInt(domchgstack_.size())) {
    assert(old_infeasible);
    assert(k == HighsInt(domchgstack_.size()) - 1);
    infeasible_ = false;
    infeasible_reason = Reason::unspecified();
  }
  while (k >= 0) {
    double prevbound = prevboundval_[k].first;
    HighsInt prevpos = prevboundval_[k].second;
    assert(prevpos < k);

    mipsolver->mipdata_->debugSolution.boundChangeRemoved(*this,
                                                          domchgstack_[k]);

    {
      HighsInt& slot = posSlot(domchgstack_[k]);
      assert(slot == k);
      slot = prevpos;
    }
    if (prevpos != -1) domchgflags_[prevpos] &= ~kDomchgSuperseded;

    // change back to global bound; an entry pushed after the last flag
    // clearing still has its complementarity marks set
    doChangeBound({prevbound, domchgstack_[k].column,
                   domchgstack_[k].boundtype, domchgstack_[k].isRow},
                  complQueue_.marksLive(k));

    if (infeasible_ && infeasible_pos == k) {
      assert(old_infeasible);
      assert(k == HighsInt(domchgstack_.size()) - 1);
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

  HighsInt numreason = domchgreason_.size();
  for (HighsInt i = k + 1; i < numreason; ++i)
    markPropagateCut(domchgreason_[i]);

  if (k < 0) {
    if (stackWatchPos_ > 0) stackWatchPos_ = -1;
    anchoredRowsBacktracked(0);
    domchgstack_.clear();
    stackFloor_ = 0;
    complQueue_.stackCleared();
    prevboundval_.clear();
    domchgreason_.clear();
    domchgflags_.clear();
    branchPos_.clear();
    return DomainChange({0.0, -1, HighsBoundType::kLower});
  }

  DomainChange backtrackboundchg = domchgstack_[k];
  domchgstack_.erase(domchgstack_.begin() + k, domchgstack_.end());
  if (stackFloor_ > k) stackFloor_ = k;
  if (stackWatchPos_ > k) stackWatchPos_ = -1;
  complQueue_.stackShrunk(k);
  anchoredRowsBacktracked(k);
  domchgreason_.resize(k);
  prevboundval_.resize(k);
  domchgflags_.resize(k);

  return backtrackboundchg;
}

bool VariableDomain::propagate() {
  std::vector<HighsInt> propagateinds;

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
  // their own private VariableDomain copies concurrently, and
  // propagate() is not re-entrant on a single domain, so one buffer per
  // domain is safe. (perf measurements: docs/internal/misc.md)
  if (changedboundbuf_.size() < changedboundsize)
    changedboundbuf_.resize(changedboundsize);
  DomainChange* changedbounds = changedboundbuf_.data();

  HighsInt rounds = 0;
  while (havePropagationRows()) {
    if (propagateRoundLimit_ >= 0 && rounds++ >= propagateRoundLimit_) break;
    if (objProp_.isActive()) objProp_.propagate();

    const HighsInt numConflictPools = conflictPoolPropagation.size();
    for (HighsInt conflictPool = 0; conflictPool < numConflictPools;
         ++conflictPool) {
      auto& conflictprop = conflictPoolPropagation[conflictPool];
      while (!conflictprop.propagateConflictInds_.empty()) {
        propagateinds.swap(conflictprop.propagateConflictInds_);

        for (HighsInt conflict : propagateinds)
          conflictprop.propagateConflict(conflict);

        propagateinds.clear();
      }
    }

    if (!propagateinds_.empty()) {
      propagateinds.swap(propagateinds_);

      HighsInt numproprows = propagateinds.size();
      prop_work_ += numproprows;
      const HighsInt* ARstart = mipsolver->mipdata_->ARstart_.data();
      for (HighsInt i = 0; i != numproprows; ++i) {
        HighsInt row = propagateinds[i];
        propagateflags_[row] = 0;
        prop_row_entries_ += ARstart[row + 1] - ARstart[row];
      }

      if (!infeasible_) {
        propRowNumChangedBounds_.assign(
            numproprows, std::make_pair(HighsInt{0}, HighsInt{0}));

        // Both sides in one scan, except under the shadow instruments,
        // which need the separate per-side scans.
        const bool propRowBoth =
            propRowSkipMode() != PropRowSkip::kShadow &&
            !propFusedCapacityShadowOn();
        auto propagateIndex = [&](HighsInt k) {
          HighsInt i = propagateinds[k];
          HighsInt start = mipsolver->mipdata_->ARstart_[i];
          HighsInt end = mipsolver->mipdata_->ARstart_[i + 1];
          HighsInt Rlen = end - start;
          const HighsInt* Rindex = mipsolver->mipdata_->ARindex_.data() + start;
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
          const double feastol = mipsolver->mipdata_->feastol;
          const bool doupper = !rowUpperRedundant(i, row_upper_[i], feastol);
          if (doupper && propRowBoth && activitymininf_[i] <= 1) {
            activitymin_[i].renormalize();
            const bool dolower = !rowLowerRedundant(i, row_lower_[i], feastol);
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

          if (!rowLowerRedundant(i, row_lower_[i], feastol)) {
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

        // printf("numproprows (model): %" HIGHSINT_FORMAT "\n", numproprows);

        for (HighsInt k = 0; k != numproprows; ++k) propagateIndex(k);

        for (HighsInt k = 0; k != numproprows; ++k) {
          HighsInt i = propagateinds[k];

          if (propRowNumChangedBounds_[k].first != 0) {
            HighsInt start = 2 * mipsolver->mipdata_->ARstart_[i];
            HighsInt end = start + propRowNumChangedBounds_[k].first;
            for (HighsInt j = start; j != end && !infeasible_; ++j)
              changeBound(changedbounds[j], Reason::modelRowUpper(i));

            if (infeasible_) break;
          }
          if (propRowNumChangedBounds_[k].second != 0) {
            HighsInt start = 2 * mipsolver->mipdata_->ARstart_[i] +
                             propRowNumChangedBounds_[k].first;
            HighsInt end = start + propRowNumChangedBounds_[k].second;
            for (HighsInt j = start; j != end && !infeasible_; ++j)
              changeBound(changedbounds[j], Reason::modelRowLower(i));

            if (infeasible_) break;
          }
        }
      }

      propagateinds.clear();
    }

    const HighsInt numpools = cutpoolpropagation.size();
    for (HighsInt cutpool = 0; cutpool != numpools; ++cutpool) {
      auto& cutpoolprop = cutpoolpropagation[cutpool];
      if (!cutpoolprop.propagatecutinds_.empty()) {
        propagateinds.swap(cutpoolprop.propagatecutinds_);

        HighsInt numproprows = propagateinds.size();
      prop_work_ += numproprows;
        const HighsDynamicRowMatrix& cutmatrix =
            cutpoolprop.cutpool->getMatrix();
        for (HighsInt i = 0; i != numproprows; ++i) {
          HighsInt cut = propagateinds[i];
          cutpoolprop.propagatecutflags_[cut] &= 2;
          if (!(cutpoolprop.propagatecutflags_[cut] & 2))
            prop_row_entries_ +=
                cutmatrix.getRowEnd(cut) - cutmatrix.getRowStart(cut);
        }

        if (!infeasible_) {
          propRowNumChangedBounds_.assign(
              numproprows, std::make_pair(HighsInt{0}, HighsInt{0}));

          auto propagateIndex = [&](HighsInt k) {
            HighsInt i = propagateinds[k];
            // first check if cut is marked as deleted
            if (cutpoolprop.propagatecutflags_[i] & 2) return;

            HighsInt Rlen;
            const HighsInt* Rindex;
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

          // printf("numproprows (cuts): %" HIGHSINT_FORMAT "\n", numproprows);

          for (HighsInt k = 0; k != numproprows; ++k) propagateIndex(k);

          for (HighsInt k = 0; k != numproprows; ++k) {
            HighsInt i = propagateinds[k];
            if (propRowNumChangedBounds_[k].first != 0) {
              cutpoolprop.cutpool->resetAge(
                  i, mipsolver->mipdata_->parallelLockActive());
              HighsInt start = cutpoolprop.cutpool->getMatrix().getRowStart(i);
              HighsInt end = start + propRowNumChangedBounds_[k].first;
              for (HighsInt j = start; j != end && !infeasible_; ++j)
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
    const bool node_profile = mipsolver->mipdata_->counters_.nodeProfile();
    if (!infeasible_ && !havePropagationRows()) {
      if (node_profile) {
        const size_t _c0 = domchgstack_.size();
        const bool _inf0 = infeasible_;
        const double _t0 = mipsolver->timer_.read();
        propagateComplementarity();
        mipsolver->mipdata_->counters_.compl_prop_time_ += mipsolver->timer_.read() - _t0;
        mipsolver->mipdata_->counters_.compl_prop_changes_ +=
            (int64_t)(domchgstack_.size() - _c0);
        if (!_inf0 && infeasible_) ++mipsolver->mipdata_->counters_.compl_prop_infeas_;
        ++mipsolver->mipdata_->counters_.compl_prop_calls_;
      } else {
        propagateComplementarity();
      }
    }
  }

  return true;
}

double VariableDomain::getColLowerPos(HighsInt col, HighsInt stackpos,
                                   HighsInt& pos) const {
  double lb = col_lower_[col];
  pos = colLowerPos_[col];
  while (pos > stackpos || (pos != -1 && prevboundval_[pos].first == lb)) {
    lb = prevboundval_[pos].first;
    pos = prevboundval_[pos].second;
  }
  return lb;
}

double VariableDomain::getColUpperPos(HighsInt col, HighsInt stackpos,
                                   HighsInt& pos) const {
  double ub = col_upper_[col];
  pos = colUpperPos_[col];
  while (pos > stackpos || (pos != -1 && prevboundval_[pos].first == ub)) {
    ub = prevboundval_[pos].first;
    pos = prevboundval_[pos].second;
  }
  return ub;
}

void VariableDomain::conflictAnalysis(HighsConflictPool& conflictPool,
                                   VariableDomain& globaldom,
                                   HighsPseudocost& pseudocost) {
  // Complementarity branchings are disjunctions over PAIRS of variables
  // (ub(s)=0 OR ub(lambda)=0); the conflict machinery assumes the negation of
  // a branching bound is the complementary bound of the SAME variable, which
  // does not hold here -- derived conflicts can cut off feasible regions.
  if (mipsolver->model_->bilevel_.hasComplementarityPairs())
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

void VariableDomain::conflictAnalysis(const HighsInt* proofinds,
                                   const double* proofvals, HighsInt prooflen,
                                   double proofrhs,
                                   HighsConflictPool& conflictPool,
                                   VariableDomain& globaldom,
                                   HighsPseudocost& pseudocost) {
  // Complementarity branchings are disjunctions over PAIRS of variables
  // (ub(s)=0 OR ub(lambda)=0); the conflict machinery assumes the negation of
  // a branching bound is the complementary bound of the SAME variable, which
  // does not hold here -- derived conflicts can cut off feasible regions.
  if (mipsolver->model_->bilevel_.hasComplementarityPairs())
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

void VariableDomain::conflictAnalyzeReconvergence(
    const DomainChange& domchg, const HighsInt* proofinds,
    const double* proofvals, HighsInt prooflen, double proofrhs,
    HighsConflictPool& conflictPool, VariableDomain& globaldom,
    HighsPseudocost& pseudocost) {
  // Complementarity branchings are disjunctions over PAIRS of variables
  // (ub(s)=0 OR ub(lambda)=0); the conflict machinery assumes the negation of
  // a branching bound is the complementary bound of the SAME variable, which
  // does not hold here -- derived conflicts can cut off feasible regions.
  if (mipsolver->model_->bilevel_.hasComplementarityPairs())
    return;

  if (&globaldom == this) return;

  if (globaldom.infeasible()) return;

  globaldom.propagate();
  if (globaldom.infeasible()) return;

  ConflictSet conflictSet(*this, globaldom);

  HighsInt ninfmin;
  HighsCDouble activitymin;
  globaldom.computeMinActivity(0, prooflen, proofinds, proofvals, ninfmin,
                               activitymin);
  if (ninfmin != 0) return;

  if (!conflictSet.explainBoundChangeLeq(
          conflictSet.reconvergenceFrontier,
          ConflictSet::LocalDomChg{HighsInt(domchgstack_.size()), domchg},
          proofinds, proofvals, prooflen, proofrhs, activitymin))
    return;

  if (10 * conflictSet.resolvedDomainChanges.size() >
      1000 + 3 * mipsolver->mipdata_->integral_cols.size())
    return;

  conflictSet.reconvergenceFrontier.insert(
      conflictSet.resolvedDomainChanges.begin(),
      conflictSet.resolvedDomainChanges.end());

  HighsInt depth = branchPos_.size();

  while (depth > 0) {
    HighsInt branchPos = branchPos_[depth - 1];
    if (domchgstack_[branchPos].boundval != prevboundval_[branchPos].first)
      break;

    --depth;
  }

  conflictSet.resolveDepth(conflictSet.reconvergenceFrontier, depth, 0,
                           pseudocost);
  conflictPool.addReconvergenceCut(*this, conflictSet.reconvergenceFrontier,
                                   domchg);
}

void VariableDomain::tightenCoefficients(HighsInt* inds, double* vals,
                                      HighsInt len, double& rhs) const {
  HighsCDouble maxactivity = 0;

  for (HighsInt i = 0; i != len; ++i) {
    if (vals[i] > 0) {
      if (col_upper_[inds[i]] == kHighsInf) return;

      maxactivity += static_cast<HighsCDouble>(col_upper_[inds[i]]) * vals[i];
    } else {
      if (col_lower_[inds[i]] == -kHighsInf) return;

      maxactivity += static_cast<HighsCDouble>(col_lower_[inds[i]]) * vals[i];
    }
  }

  HighsCDouble maxabscoef = maxactivity - rhs;
  if (maxabscoef > mipsolver->mipdata_->feastol) {
    // An integer column's coefficient may be cut to any magnitude d at or
    // above maxactivity - rhs, with the side lowered by (|a| - d) times the
    // bound the term attains its maximum at; d is that difference rounded
    // up, the side is summed exactly and rounded up once.
    const double d = roundCutRhs(maxabscoef, CutSense::kLe);
    HighsCDouble upper = rhs;
    HighsInt tightened = 0;
    for (HighsInt i = 0; i != len; ++i) {
      if (mipsolver->isColContinuous(inds[i])) continue;
      if (vals[i] > d) {
        HighsCDouble delta = HighsCDouble(vals[i]) - d;
        upper -= delta * col_upper_[inds[i]];
        vals[i] = d;
        ++tightened;
      } else if (vals[i] < -d) {
        HighsCDouble delta = HighsCDouble(-vals[i]) - d;
        upper += delta * col_lower_[inds[i]];
        vals[i] = -d;
        ++tightened;
      }
    }

    if (tightened != 0) {
      // printf("tightened %" HIGHSINT_FORMAT " coefficients, rhs changed from
      // %g to %g\n",
      //       tightened, rhs, double(upper));
      rhs = roundCutRhs(upper, CutSense::kLe);
    }
  }
}

HighsCDouble VariableDomain::getMinCutActivity(const HighsCutPool& cutpool,
                                            HighsInt cut) const {
  for (auto& cutpoolprop : cutpoolpropagation) {
    if (cutpoolprop.cutpool == &cutpool) {
      // assert((cutpoolprop.propagatecutflags_[cut] & 2) == 0);

      return cut < (HighsInt)cutpoolprop.propagatecutflags_.size() &&
                     (cutpoolprop.propagatecutflags_[cut] & 2) == 0 &&
                     cutpoolprop.activitycutsinf_[cut] == 0
                 ? cutpoolprop.activitycuts_[cut]
                 : HighsCDouble(-kHighsInf);
    }
  }

  return HighsCDouble(-kHighsInf);
}

DomainChange VariableDomain::flip(const DomainChange& domchg) const {
  if (domchg.boundtype == HighsBoundType::kLower) {
    DomainChange flipped{domchg.boundval - mipsolver->mipdata_->feastol,
                              domchg.column, HighsBoundType::kUpper};
    if (mipsolver->isColIntegral(domchg.column))
      flipped.boundval = std::floor(flipped.boundval);
    return flipped;
  } else {
    DomainChange flipped{domchg.boundval + mipsolver->mipdata_->feastol,
                              domchg.column, HighsBoundType::kLower};
    if (mipsolver->isColIntegral(domchg.column))
      flipped.boundval = std::ceil(flipped.boundval);
    return flipped;
  }
}

double VariableDomain::feastol() const { return mipsolver->mipdata_->feastol; }

VariableDomain::ConflictSet::ConflictSet(VariableDomain& localdom_,
                                      const VariableDomain& globaldom_)
    : localdom(localdom_),
      globaldom(globaldom_),
      reasonSideFrontier(),
      reconvergenceFrontier(),
      resolveQueue(),
      resolvedDomainChanges() {}

// The relaxed bound of an explanation entry, from its exact value: rounded to
// double towards the original bound (up for a lower bound, down for an upper
// one), so that the entry still contributes the activity the explanation
// needs, and then to the integer in that direction for an integral column.
static double relaxedBound(HighsCDouble exact, HighsBoundType boundtype,
                           bool integral) {
  double bound = double(exact);
  if (boundtype == HighsBoundType::kLower) {
    if (double(exact - bound) > 0) bound = std::nextafter(bound, kHighsInf);
    if (integral) bound = std::ceil(bound);
  } else {
    if (double(exact - bound) < 0) bound = std::nextafter(bound, -kHighsInf);
    if (integral) bound = std::floor(bound);
  }
  return bound;
}

static inline double computePrio(double val, double bound, double globalbound,
                                 int64_t numnodes) {
  return std::fabs(val * (bound - globalbound) *
                   static_cast<double>(1 + numnodes));
}

bool VariableDomain::ConflictSet::explainBoundChangeGeq(
    const std::set<LocalDomChg>& currentFrontier, const LocalDomChg& domchg,
    const HighsInt* inds, const double* vals, HighsInt len, double rhs,
    HighsCDouble maxAct) {
  if (double(maxAct) == kHighsInf ||
      std::abs(double(maxAct)) > kHighsInvMacheps)
    return false;

  // get the coefficient value of the column for which we want to explain
  // the bound change
  double domchgVal = 0;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  HighsCDouble M = maxAct;
  for (HighsInt i = 0; i < len; ++i) {
    HighsInt col = inds[i];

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
          currentFrontier.find(LocalDomChg{cand.boundPos, DomainChange()});
      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_upper_[col])
          M += vals[i] * (static_cast<HighsCDouble>(cand.baseBound) -
                          globaldom.col_upper_[col]);
        if (cand.baseBound <= ub) continue;
      } else
        cand.baseBound = globaldom.col_upper_[col];

      cand.delta = vals[i] * (static_cast<HighsCDouble>(ub) - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    } else {
      double lb = localdom.getColLowerPos(col, domchg.pos, cand.boundPos);
      if (globaldom.col_lower_[col] >= lb || cand.boundPos == -1) continue;
      auto it =
          currentFrontier.find(LocalDomChg{cand.boundPos, DomainChange()});

      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_lower_[col])
          M += vals[i] * (static_cast<HighsCDouble>(cand.baseBound) -
                          globaldom.col_lower_[col]);
        if (cand.baseBound >= lb) continue;
      } else
        cand.baseBound = globaldom.col_lower_[col];

      cand.delta = vals[i] * (static_cast<HighsCDouble>(lb) - cand.baseBound);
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
  HighsCDouble b0 = domchg.domchg.boundval;
  if (!localdom.mipsolver->isColContinuous(domchg.domchg.column)) {
    // in case of an integral variable the bound was rounded and can be
    // relaxed by 1-feastol. We use 1 - 10 * feastol for numerical safety.
    if (domchg.domchg.boundtype == HighsBoundType::kLower)
      b0 -= (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
    else
      b0 += (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
  } else {
    // for a continuous variable we relax the bound by epsilon to
    // accommodate for tiny rounding errors
    if (domchg.domchg.boundtype == HighsBoundType::kLower)
      b0 -= localdom.mipsolver->mipdata_->epsilon;
    else
      b0 += localdom.mipsolver->mipdata_->epsilon;
  }

  // now multiply the bound constraint with the coefficient value in the
  // constraint to obtain b0
  b0 *= domchgVal;

  // compute the lower bound of M that is necessary
  HighsCDouble Mupper = rhs - b0;

  // M is the current residual activity initially
  if (domchgVal < 0)
    M -= static_cast<HighsCDouble>(domchgVal) *
         globaldom.col_lower_[domchg.domchg.column];
  else
    M -= static_cast<HighsCDouble>(domchgVal) *
         globaldom.col_upper_[domchg.domchg.column];

  return resolveLinearGeq(M, Mupper, vals);
}

bool VariableDomain::ConflictSet::explainBoundChangeLeq(
    const std::set<LocalDomChg>& currentFrontier, const LocalDomChg& domchg,
    const HighsInt* inds, const double* vals, HighsInt len, double rhs,
    HighsCDouble minAct) {
  if (double(minAct) == -kHighsInf ||
      std::abs(double(minAct)) > kHighsInvMacheps)
    return false;
  // get the coefficient value of the column for which we want to explain
  // the bound change
  double domchgVal = 0;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  HighsCDouble M = minAct;
  for (HighsInt i = 0; i < len; ++i) {
    HighsInt col = inds[i];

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
          currentFrontier.find(LocalDomChg{cand.boundPos, DomainChange()});

      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_lower_[col])
          M += vals[i] * (static_cast<HighsCDouble>(cand.baseBound) -
                          globaldom.col_lower_[col]);
        if (cand.baseBound >= lb) continue;
      } else
        cand.baseBound = globaldom.col_lower_[col];

      cand.delta = vals[i] * (static_cast<HighsCDouble>(lb) - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    } else {
      double ub = localdom.getColUpperPos(col, domchg.pos, cand.boundPos);
      if (globaldom.col_upper_[col] <= ub || cand.boundPos == -1) continue;
      auto it =
          currentFrontier.find(LocalDomChg{cand.boundPos, DomainChange()});
      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_upper_[col])
          M += vals[i] * (static_cast<HighsCDouble>(cand.baseBound) -
                          globaldom.col_upper_[col]);
        if (cand.baseBound <= ub) continue;
      } else
        cand.baseBound = globaldom.col_upper_[col];

      cand.delta = vals[i] * (static_cast<HighsCDouble>(ub) - cand.baseBound);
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
  HighsCDouble b0 = domchg.domchg.boundval;
  if (!localdom.mipsolver->isColContinuous(domchg.domchg.column)) {
    // in case of an integral variable the bound was rounded and can be
    // relaxed by 1-feastol. We use 1 - 10 * feastol for numerical safety
    if (domchg.domchg.boundtype == HighsBoundType::kLower)
      b0 -= (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
    else
      b0 += (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
  } else {
    // for a continuous variable we relax the bound by epsilon to
    // accommodate for tiny rounding errors
    if (domchg.domchg.boundtype == HighsBoundType::kLower)
      b0 -= localdom.mipsolver->mipdata_->epsilon;
    else
      b0 += localdom.mipsolver->mipdata_->epsilon;
  }

  // now multiply the bound constraint with the coefficient value in the
  // constraint to obtain b0
  b0 *= domchgVal;

  // compute the lower bound of M that is necessary
  HighsCDouble Mlower = rhs - b0;

  // M is the global residual activity initially
  if (domchgVal < 0)
    M -= static_cast<HighsCDouble>(domchgVal) *
         globaldom.col_upper_[domchg.domchg.column];
  else
    M -= static_cast<HighsCDouble>(domchgVal) *
         globaldom.col_lower_[domchg.domchg.column];

  return resolveLinearLeq(M, Mlower, vals);
}

bool VariableDomain::ConflictSet::resolveLinearGeq(HighsCDouble M,
                                                   HighsCDouble Mupper,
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
             (HighsInt)localdom.domchgstack_.size());
      covered = double(M - Mupper);
      if (covered <= 0) break;
    }

    if (covered > 0) return false;

    if (covered < -localdom.feastol()) {
      // there is room for relaxing bounds / dropping unneeded bound changes
      // from the explanation
      // HighsInt numRelaxed = 0;
      // HighsInt numDropped = 0;
      for (HighsInt k = resolvedDomainChanges.size() - 1; k >= 0; --k) {
        ResolveCandidate& reasonDomchg = resolveBuffer[k];
        LocalDomChg& locdomchg = resolvedDomainChanges[k];
        HighsInt i = reasonDomchg.valuePos;
        HighsInt col = locdomchg.domchg.column;
        if (locdomchg.domchg.boundtype == HighsBoundType::kLower) {
          double lb = locdomchg.domchg.boundval;
          double glb = reasonDomchg.baseBound;
          double relaxLb = relaxedBound(
              ((Mupper - (M - reasonDomchg.delta)) / vals[i]) + glb,
              HighsBoundType::kLower,
              !localdom.mipsolver->isColContinuous(col));

          if (relaxLb - lb >= -localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxLb;

          // only drop if the explanation stays valid without this entry
          if (relaxLb - glb <= localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mupper <= localdom.feastol()) {
            // domain change can be fully removed from conflict
            HighsInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            if (!localdom.walkBoundChain(locdomchg.pos, relaxLb, HighsInt{1}))
              return false;

            // bound can be relaxed
            M += vals[i] * (static_cast<HighsCDouble>(relaxLb) - lb);
            // ++numRelaxed;
          }

          covered = double(M - Mupper);
          if (covered >= -localdom.feastol()) break;
        } else {
          double ub = locdomchg.domchg.boundval;
          double gub = reasonDomchg.baseBound;
          double relaxUb = relaxedBound(
              ((Mupper - (M - reasonDomchg.delta)) / vals[i]) + gub,
              HighsBoundType::kUpper,
              !localdom.mipsolver->isColContinuous(col));

          if (relaxUb - ub <= localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxUb;

          // only drop if the explanation stays valid without this entry
          if (relaxUb - gub >= -localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mupper <= localdom.feastol()) {
            // domain change can be fully removed from conflict
            HighsInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            // bound can be relaxed
            if (!localdom.walkBoundChain(locdomchg.pos, relaxUb, HighsInt{-1}))
              return false;

            M += vals[i] * (static_cast<HighsCDouble>(relaxUb) - ub);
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

bool VariableDomain::ConflictSet::resolveLinearLeq(HighsCDouble M,
                                                   HighsCDouble Mlower,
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
             (HighsInt)localdom.domchgstack_.size());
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
      // HighsInt numRelaxed = 0;
      // HighsInt numDropped = 0;
      for (HighsInt k = resolvedDomainChanges.size() - 1; k >= 0; --k) {
        ResolveCandidate& reasonDomchg = resolveBuffer[k];
        LocalDomChg& locdomchg = resolvedDomainChanges[k];
        HighsInt i = reasonDomchg.valuePos;
        HighsInt col = locdomchg.domchg.column;
        if (locdomchg.domchg.boundtype == HighsBoundType::kLower) {
          double lb = locdomchg.domchg.boundval;
          double glb = reasonDomchg.baseBound;
          double relaxLb = relaxedBound(
              ((Mlower - (M - reasonDomchg.delta)) / vals[i]) + glb,
              HighsBoundType::kLower,
              !localdom.mipsolver->isColContinuous(col));

          if (relaxLb - lb >= -localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxLb;

          // only drop if the explanation stays valid without this entry
          if (relaxLb - glb <= localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mlower >= -localdom.feastol()) {
            // domain change can be fully removed from conflict
            HighsInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            // bound can be relaxed
            if (!localdom.walkBoundChain(locdomchg.pos, relaxLb, HighsInt{1}))
              return false;

            M += vals[i] * (static_cast<HighsCDouble>(relaxLb) - lb);
            // ++numRelaxed;
          }

          covered = double(M - Mlower);
          if (covered <= localdom.feastol()) break;
        } else {
          double ub = locdomchg.domchg.boundval;
          double gub = reasonDomchg.baseBound;
          double relaxUb = relaxedBound(
              ((Mlower - (M - reasonDomchg.delta)) / vals[i]) + gub,
              HighsBoundType::kUpper,
              !localdom.mipsolver->isColContinuous(col));

          if (relaxUb - ub <= localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxUb;

          // only drop if the explanation stays valid without this entry
          if (relaxUb - gub >= -localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mlower >= -localdom.feastol()) {
            // domain change can be fully removed from conflict
            HighsInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            // bound can be relaxed
            if (!localdom.walkBoundChain(locdomchg.pos, relaxUb, HighsInt{-1}))
              return false;

            M += vals[i] * (static_cast<HighsCDouble>(relaxUb) - ub);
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

bool VariableDomain::ConflictSet::explainInfeasibility() {
  switch (localdom.infeasible_reason.type) {
    case Reason::kUnknown:
    case Reason::kBranching:
      return false;
    case Reason::kConflictingBounds: {
      resolvedDomainChanges.clear();
      HighsInt conflictingBoundPos = localdom.infeasible_reason.index;
      HighsInt col = localdom.domchgstack_[conflictingBoundPos].column;

      resolvedDomainChanges.push_back(LocalDomChg{
          conflictingBoundPos, localdom.domchgstack_[conflictingBoundPos]});

      HighsInt otherBoundPos;
      if (localdom.domchgstack_[conflictingBoundPos].boundtype ==
          HighsBoundType::kLower) {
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
      HighsInt rowIndex = localdom.infeasible_reason.index;
      // The explanation reads the model side. Conflict analysis runs only
      // on solves without row bound changes (no pairs, no row entry on the
      // stack), where every node-local side is the model's.
      assert(localdom.row_lower_[rowIndex] ==
             localdom.mipsolver->rowLower(rowIndex));

      // retrieve the matrix values of the cut
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      HighsCDouble maxAct = globaldom.getMaxActivityExact(rowIndex);

      return explainInfeasibilityGeq(
          inds, vals, len, localdom.mipsolver->rowLower(rowIndex), maxAct);
    }
    case Reason::kModelRowUpper: {
      HighsInt rowIndex = localdom.infeasible_reason.index;
      // The explanation reads the model side. Conflict analysis runs only
      // on solves without row bound changes (no pairs, no row entry on the
      // stack), where every node-local side is the model's.
      assert(localdom.row_upper_[rowIndex] ==
             localdom.mipsolver->rowUpper(rowIndex));

      // retrieve the matrix values of the cut
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      HighsCDouble minAct = globaldom.getMinActivityExact(rowIndex);

      return explainInfeasibilityLeq(
          inds, vals, len, localdom.mipsolver->rowUpper(rowIndex), minAct);
    }
    case Reason::kObjective: {
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      double rhs;

      localdom.objProp_.getPropagationConstraint(localdom.infeasible_pos, vals,
                                                 inds, len, rhs);

      HighsInt ninfmin;
      HighsCDouble minAct;
      globaldom.computeMinActivity(0, len, inds, vals, ninfmin, minAct);
      // This case should only happen when a globally unbounded column is
      // bounded in the local domain, e.g., by a branching choice in some
      // heuristic.
      if (ninfmin > 0) return false;

      return explainInfeasibilityLeq(inds, vals, len, rhs, minAct);
    }
    default:
      assert(localdom.infeasible_reason.type >= 0);
      assert(localdom.infeasible_reason.type <
             HighsInt(localdom.cutpoolpropagation.size() +
                      localdom.conflictPoolPropagation.size()));

      if (localdom.infeasible_reason.type <
          (HighsInt)localdom.cutpoolpropagation.size()) {
        HighsInt cutpoolIndex = localdom.infeasible_reason.type;
        HighsInt cutIndex = localdom.infeasible_reason.index;

        // retrieve the matrix values of the cut
        HighsInt len;
        const HighsInt* inds;
        const double* vals;
        localdom.cutpoolpropagation[cutpoolIndex].cutpool->getCut(cutIndex, len,
                                                                  inds, vals);

        HighsCDouble minAct = globaldom.getMinCutActivity(
            *localdom.cutpoolpropagation[cutpoolIndex].cutpool, cutIndex);

        return explainInfeasibilityLeq(inds, vals, len,
                                       localdom.cutpoolpropagation[cutpoolIndex]
                                           .cutpool->getRhs()[cutIndex],
                                       minAct);
      } else {
        HighsInt conflictPoolIndex = localdom.infeasible_reason.type -
                                     localdom.cutpoolpropagation.size();
        HighsInt conflictIndex = localdom.infeasible_reason.index;

        if (localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictFlag_[conflictIndex] &
            8)
          return false;

        // retrieve the conflict entries
        auto conflictRange =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictRanges()[conflictIndex];
        const DomainChange* conflict =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictEntryVector()
                .data() +
            conflictRange.first;
        HighsInt len = conflictRange.second - conflictRange.first;

        return explainInfeasibilityConflict(conflict, len);
      }
  }
}

bool VariableDomain::ConflictSet::explainInfeasibilityConflict(
    const DomainChange* conflict, HighsInt len) {
  resolvedDomainChanges.clear();
  for (HighsInt i = 0; i < len; ++i) {
    if (globaldom.isActive(conflict[i])) continue;

    HighsInt pos;
    if (conflict[i].boundtype == HighsBoundType::kLower) {
      double lb = localdom.getColLowerPos(conflict[i].column,
                                          localdom.infeasible_pos, pos);
      if (pos == -1 || lb < conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, HighsInt{1}))
        return false;
    } else {
      double ub = localdom.getColUpperPos(conflict[i].column,
                                          localdom.infeasible_pos, pos);
      if (pos == -1 || ub > conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, HighsInt{-1}))
        return false;
    }

    resolvedDomainChanges.push_back(LocalDomChg{pos, conflict[i]});
  }

  return true;
}

bool VariableDomain::ConflictSet::explainInfeasibilityGeq(const HighsInt* inds,
                                                       const double* vals,
                                                       HighsInt len, double rhs,
                                                       HighsCDouble maxAct) {
  if (double(maxAct) == kHighsInf ||
      std::abs(double(maxAct)) > kHighsInvMacheps)
    return false;

  HighsInt infeasible_pos = kHighsIInf;
  if (localdom.infeasible_) infeasible_pos = localdom.infeasible_pos;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  for (HighsInt i = 0; i < len; ++i) {
    HighsInt col = inds[i];

    ResolveCandidate cand;
    cand.valuePos = i;

    if (vals[i] > 0) {
      double ub = localdom.getColUpperPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_upper_[col];
      if (cand.baseBound <= ub || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (static_cast<HighsCDouble>(ub) - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    } else {
      double lb = localdom.getColLowerPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_lower_[col];
      if (cand.baseBound >= lb || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (static_cast<HighsCDouble>(lb) - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    }

    resolveBuffer.push_back(cand);
  }

  pdqsort(resolveBuffer.begin(), resolveBuffer.end());

  // compute the lower bound of M that is necessary
  HighsCDouble Mupper = HighsCDouble(rhs) -
                        std::max(10.0, std::fabs(rhs)) *
                            localdom.mipsolver->mipdata_->feastol;

  assert(reasonSideFrontier.empty());
  return resolveLinearGeq(maxAct, Mupper, vals);
}

bool VariableDomain::ConflictSet::explainInfeasibilityLeq(const HighsInt* inds,
                                                       const double* vals,
                                                       HighsInt len, double rhs,
                                                       HighsCDouble minAct) {
  if (double(minAct) == -kHighsInf ||
      std::abs(double(minAct)) > kHighsInvMacheps)
    return false;

  HighsInt infeasible_pos = kHighsIInf;
  if (localdom.infeasible_) infeasible_pos = localdom.infeasible_pos;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  for (HighsInt i = 0; i < len; ++i) {
    HighsInt col = inds[i];

    ResolveCandidate cand;
    cand.valuePos = i;

    if (vals[i] > 0) {
      double lb = localdom.getColLowerPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_lower_[col];
      if (cand.baseBound >= lb || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (static_cast<HighsCDouble>(lb) - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    } else {
      double ub = localdom.getColUpperPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_upper_[col];
      if (cand.baseBound <= ub || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (static_cast<HighsCDouble>(ub) - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    }

    resolveBuffer.push_back(cand);
  }

  pdqsort(resolveBuffer.begin(), resolveBuffer.end());

  // compute the lower bound of M that is necessary
  HighsCDouble Mlower = HighsCDouble(rhs) +
                        std::max(10.0, std::fabs(rhs)) *
                            localdom.mipsolver->mipdata_->feastol;

  return resolveLinearLeq(minAct, Mlower, vals);
}

bool VariableDomain::ConflictSet::explainBoundChange(
    const std::set<LocalDomChg>& currentFrontier, LocalDomChg domchg) {
  switch (localdom.domchgreason_[domchg.pos].type) {
    case Reason::kUnknown:
    case Reason::kBranching:
    case Reason::kConflictingBounds:
      return false;
    case Reason::kCliqueTable: {
      HighsInt col = localdom.domchgreason_[domchg.pos].index >> 1;
      HighsInt val = localdom.domchgreason_[domchg.pos].index & 1;
      resolvedDomainChanges.clear();
      HighsInt boundPos;
      if (val) {
        assert(localdom.colLowerPos_[col] >= 0);
        assert(localdom.colLowerPos_[col] <
               (HighsInt)localdom.domchgstack_.size());

        localdom.getColLowerPos(col, domchg.pos, boundPos);
      } else {
        assert(localdom.colUpperPos_[col] >= 0);
        assert(localdom.colUpperPos_[col] <
               (HighsInt)localdom.domchgstack_.size());

        localdom.getColUpperPos(col, domchg.pos, boundPos);
      }

      if (boundPos != -1)
        resolvedDomainChanges.push_back(
            LocalDomChg{boundPos, localdom.domchgstack_[boundPos]});

      return true;
    }
    case Reason::kModelRowLower: {
      HighsInt rowIndex = localdom.domchgreason_[domchg.pos].index;
      // The explanation reads the model side. Conflict analysis runs only
      // on solves without row bound changes (no pairs, no row entry on the
      // stack), where every node-local side is the model's.
      assert(localdom.row_lower_[rowIndex] ==
             localdom.mipsolver->rowLower(rowIndex));

      // retrieve the matrix values of the cut
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      HighsCDouble maxAct = globaldom.getMaxActivityExact(rowIndex);

      return explainBoundChangeGeq(currentFrontier, domchg, inds, vals, len,
                                   localdom.mipsolver->rowLower(rowIndex),
                                   maxAct);
    }
    case Reason::kModelRowUpper: {
      HighsInt rowIndex = localdom.domchgreason_[domchg.pos].index;
      // The explanation reads the model side. Conflict analysis runs only
      // on solves without row bound changes (no pairs, no row entry on the
      // stack), where every node-local side is the model's.
      assert(localdom.row_upper_[rowIndex] ==
             localdom.mipsolver->rowUpper(rowIndex));

      // retrieve the matrix values of the cut
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      HighsCDouble minAct = globaldom.getMinActivityExact(rowIndex);

      return explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len,
                                   localdom.mipsolver->rowUpper(rowIndex),
                                   minAct);
    }
    case Reason::kObjective: {
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      double rhs;

      localdom.objProp_.getPropagationConstraint(domchg.pos, vals, inds, len,
                                                 rhs, domchg.domchg.column);

      HighsInt ninfmin;
      HighsCDouble minAct;
      globaldom.computeMinActivity(0, len, inds, vals, ninfmin, minAct);
      // todo: treat case with a single infinite contribution
      if (ninfmin > 0) return false;

      return explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len,
                                   rhs, minAct);
    }
    default:
      assert(localdom.domchgreason_[domchg.pos].type >= 0);
      assert(localdom.domchgreason_[domchg.pos].type <
             (HighsInt)(localdom.cutpoolpropagation.size() +
                        localdom.conflictPoolPropagation.size()));
      if (localdom.domchgreason_[domchg.pos].type <
          (HighsInt)localdom.cutpoolpropagation.size()) {
        HighsInt cutpoolIndex = localdom.domchgreason_[domchg.pos].type;
        HighsInt cutIndex = localdom.domchgreason_[domchg.pos].index;

        // retrieve the matrix values of the cut
        HighsInt len;
        const HighsInt* inds;
        const double* vals;
        localdom.cutpoolpropagation[cutpoolIndex].cutpool->getCut(cutIndex, len,
                                                                  inds, vals);
        HighsCDouble minAct = globaldom.getMinCutActivity(
            *localdom.cutpoolpropagation[cutpoolIndex].cutpool, cutIndex);

        return explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len,
                                     localdom.cutpoolpropagation[cutpoolIndex]
                                         .cutpool->getRhs()[cutIndex],
                                     minAct);
      } else {
        HighsInt conflictPoolIndex = localdom.domchgreason_[domchg.pos].type -
                                     localdom.cutpoolpropagation.size();
        HighsInt conflictIndex = localdom.domchgreason_[domchg.pos].index;

        if (localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictFlag_[conflictIndex] &
            8)
          break;

        // retrieve the conflict entries
        auto conflictRange =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictRanges()[conflictIndex];
        const DomainChange* conflict =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictEntryVector()
                .data() +
            conflictRange.first;
        HighsInt len = conflictRange.second - conflictRange.first;

        return explainBoundChangeConflict(domchg, conflict, len);
      }
  }

  return false;
}

bool VariableDomain::ConflictSet::explainBoundChangeConflict(
    const LocalDomChg& locdomchg, const DomainChange* conflict,
    HighsInt len) {
  resolvedDomainChanges.clear();
  auto domchg = localdom.flip(locdomchg.domchg);
  bool foundDomchg = false;
  for (HighsInt i = 0; i < len; ++i) {
    if (!foundDomchg && conflict[i].column == domchg.column &&
        conflict[i].boundtype == domchg.boundtype) {
      if (conflict[i].boundtype == HighsBoundType::kLower) {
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

    HighsInt pos;
    if (conflict[i].boundtype == HighsBoundType::kLower) {
      double lb =
          localdom.getColLowerPos(conflict[i].column, locdomchg.pos - 1, pos);

      if (pos == -1 || lb < conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, HighsInt{1}))
        return false;
    } else {
      double ub =
          localdom.getColUpperPos(conflict[i].column, locdomchg.pos - 1, pos);

      if (pos == -1 || ub > conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, HighsInt{-1}))
        return false;
    }

    resolvedDomainChanges.push_back(
        LocalDomChg{pos, localdom.domchgstack_[pos]});
  }

  return foundDomchg;
}

void VariableDomain::ConflictSet::pushQueue(
    std::set<LocalDomChg>::iterator domchg) {
  resolveQueue.emplace_back(domchg);
  std::push_heap(
      resolveQueue.begin(), resolveQueue.end(),
      [](const std::set<LocalDomChg>::iterator& a,
         const std::set<LocalDomChg>::iterator& b) { return a->pos < b->pos; });
}

std::set<VariableDomain::ConflictSet::LocalDomChg>::iterator
VariableDomain::ConflictSet::popQueue() {
  assert(!resolveQueue.empty());
  std::pop_heap(
      resolveQueue.begin(), resolveQueue.end(),
      [](const std::set<LocalDomChg>::iterator& a,
         const std::set<LocalDomChg>::iterator& b) { return a->pos < b->pos; });
  std::set<LocalDomChg>::iterator elem = resolveQueue.back();
  resolveQueue.pop_back();
  return elem;
}

void VariableDomain::ConflictSet::clearQueue() { resolveQueue.clear(); }

HighsInt VariableDomain::ConflictSet::queueSize() const {
  return resolveQueue.size();
}

bool VariableDomain::ConflictSet::resolvable(HighsInt domChgPos) const {
  assert(domChgPos >= 0);
  assert(domChgPos < (HighsInt)localdom.domchgreason_.size());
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

HighsInt VariableDomain::ConflictSet::resolveDepth(std::set<LocalDomChg>& frontier,
                                                HighsInt depthLevel,
                                                HighsInt stopSize,
                                                HighsPseudocost& pseudocost,
                                                HighsInt minResolve,
                                                bool increaseConflictScore) {
  clearQueue();
  LocalDomChg startPos =
      LocalDomChg{depthLevel == 0 ? 0 : localdom.branchPos_[depthLevel - 1] + 1,
                  DomainChange()};
  while (depthLevel < (HighsInt)localdom.branchPos_.size()) {
    HighsInt branchPos = localdom.branchPos_[depthLevel];
    if (localdom.domchgstack_[branchPos].boundval !=
        localdom.prevboundval_[branchPos].first)
      break;
    // printf("skipping redundant depth\n");
    ++depthLevel;
  }

  auto iterEnd =
      depthLevel == (HighsInt)localdom.branchPos_.size()
          ? frontier.end()
          : frontier.upper_bound(LocalDomChg{localdom.branchPos_[depthLevel],
                                             DomainChange()});
  bool empty = true;
  for (auto it = frontier.lower_bound(startPos); it != iterEnd; ++it) {
    assert(it != frontier.end());
    empty = false;
    if (resolvable(it->pos)) pushQueue(it);
  }

  if (empty) return -1;

  HighsInt numResolved = 0;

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
          if (localdom.domchgstack_[i.pos].boundtype == HighsBoundType::kLower)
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

std::pair<std::set<VariableDomain::ConflictSet::LocalDomChg>::iterator, bool>
VariableDomain::ConflictSet::insertIntoFrontier(std::set<LocalDomChg>& frontier,
                                             const LocalDomChg& locdomchg) {
  // the frontier is ordered by stack position only, so if an entry for the
  // same position already exists, keep the stronger of the two relaxed bounds
  auto insertResult = frontier.insert(locdomchg);
  if (!insertResult.second) {
    double& bound = insertResult.first->domchg.boundval;
    if (locdomchg.domchg.boundtype == HighsBoundType::kLower)
      bound = std::max(bound, locdomchg.domchg.boundval);
    else
      bound = std::min(bound, locdomchg.domchg.boundval);
  }
  return insertResult;
}

HighsInt VariableDomain::ConflictSet::computeCuts(HighsInt depthLevel,
                                               HighsConflictPool& conflictPool,
                                               HighsPseudocost& pseudocost) {
  HighsInt numResolved = resolveDepth(
      reasonSideFrontier, depthLevel, 1, pseudocost,
      depthLevel == (HighsInt)localdom.branchPos_.size() ? 1 : 0, true);
  if (numResolved == -1) return -1;
  HighsInt numConflicts = 0;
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
    HighsInt numResolved =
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

void VariableDomain::ConflictSet::conflictAnalysis(HighsConflictPool& conflictPool,
                                                HighsPseudocost& pseudocost) {
  resolvedDomainChanges.reserve(localdom.domchgstack_.size());

  if (!explainInfeasibility()) return;

  pseudocost.increaseConflictWeight();

  for (const LocalDomChg& locdomchg : resolvedDomainChanges) {
    if (locdomchg.domchg.boundtype == HighsBoundType::kLower) {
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

  HighsInt numConflicts = 0;
  HighsInt lastDepth = localdom.branchPos_.size();
  // printf("start conflict analysis\n");
  HighsInt currDepth;
  for (currDepth = lastDepth; currDepth >= 0; --currDepth) {
    if (currDepth > 0) {
      // skip redundant branching changes which are just added for symmetry
      // handling
      HighsInt branchpos = localdom.branchPos_[currDepth - 1];
      if (localdom.domchgstack_[branchpos].boundval ==
          localdom.prevboundval_[branchpos].first) {
        --lastDepth;
        continue;
      }
    }
    HighsInt numNewConflicts = computeCuts(currDepth, conflictPool, pseudocost);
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

void VariableDomain::ConflictSet::conflictAnalysis(const HighsInt* proofinds,
                                                const double* proofvals,
                                                HighsInt prooflen,
                                                double proofrhs,
                                                HighsConflictPool& conflictPool,
                                                HighsPseudocost& pseudocost) {
  resolvedDomainChanges.reserve(localdom.domchgstack_.size());

  HighsInt ninfmin;
  HighsCDouble activitymin;
  globaldom.computeMinActivity(0, prooflen, proofinds, proofvals, ninfmin,
                               activitymin);
  if (ninfmin != 0) return;

  if (!explainInfeasibilityLeq(proofinds, proofvals, prooflen, proofrhs,
                               activitymin))
    return;

  pseudocost.increaseConflictWeight();
  for (const LocalDomChg& locdomchg : resolvedDomainChanges) {
    if (locdomchg.domchg.boundtype == HighsBoundType::kLower)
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

  HighsInt numConflicts = 0;
  HighsInt lastDepth = localdom.branchPos_.size();
  HighsInt currDepth;
  for (currDepth = lastDepth; currDepth >= 0; --currDepth) {
    if (currDepth > 0) {
      // skip redundant branching changes which are just added for symmetry
      // handling
      HighsInt branchpos = localdom.branchPos_[currDepth - 1];
      if (localdom.domchgstack_[branchpos].boundval ==
          localdom.prevboundval_[branchpos].first) {
        --lastDepth;
        continue;
      }
    }
    HighsInt numNewConflicts = computeCuts(currDepth, conflictPool, pseudocost);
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

void VariableDomain::clearPropagationQueues() {
  for (HighsInt row : propagateinds_) propagateflags_[row] = 0;
  propagateinds_.clear();
  for (auto& cutpoolprop : cutpoolpropagation) {
    for (HighsInt cut : cutpoolprop.propagatecutinds_)
      cutpoolprop.propagatecutflags_[cut] &= 2;
    cutpoolprop.propagatecutinds_.clear();
  }
  for (auto& conflictprop : conflictPoolPropagation) {
    for (HighsInt conflict : conflictprop.propagateConflictInds_)
      conflictprop.conflictFlag_[conflict] &= (3 | 8);
    conflictprop.propagateConflictInds_.clear();
  }
}

void VariableDomain::debugCheckStoredConflict(
    const DomainChange* entries, HighsInt len,
    HighsInt numUnweakenedLeading) const {
  mipsolver->mipdata_->debugSolution.checkStoredConflict(entries, len,
                                                        numUnweakenedLeading);
}
