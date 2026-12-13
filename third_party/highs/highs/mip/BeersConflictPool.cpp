/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "mip/BeersConflictPool.h"

#include "mip/BeersDomain.h"

// A conflict entry's `.column` holds a raw ROW index when `isRow` is set, and
// every consumer in this pool and in ConflictPoolPropagation reads it as a
// COLUMN: `variableType(entry.column)` below, `isActive`, the
// colLower/colUpperWatched_ lists, `flip`.  A row entry reaching here is
// therefore an out-of-bounds read that silently corrupts propagation rather
// than crashing -- i.e. a wrongly pruned optimum, the worst failure shape
// this subsystem has.
//
// Nothing produces one today, but the protection is thinner than it looks:
// the two BeersDomain::conflictAnalysis overloads bail on stackHasRowChange(),
// while conflictAnalyzeReconvergence (live from BeersLpRelaxation and
// BeersRedcostFixing) has NO such guard -- only its bilevel_.pairs/row_pairs
// early return keeps row literals out.  This is a net, not a live path.
//
// And the net cannot cover everything: relaxing that pairs guard would send
// row-typed stack entries into resolveDepth, where increaseConflictScoreUp is
// indexed by domchgstack_[pos].column -- a ROW index into a per-COLUMN array,
// i.e. an out-of-bounds write whenever numRow > numCol, long before any
// clause reaches this pool.  Fix that first, not this.
// It exists because dropping a clause costs only strength while being wrong
// here costs correctness, and because row-based complementarity branching
// makes row-typed domain changes a real thing in this fork.
static bool conflictHasRowEntry(
    const std::set<BeersDomain::ConflictSet::LocalDomChg>& frontier) {
  for (const BeersDomain::ConflictSet::LocalDomChg& domchg : frontier)
    if (domchg.domchg.isRow) return true;
  return false;
}

void BeersConflictPool::addConflictCut(
    const BeersDomain& domain,
    const std::set<BeersDomain::ConflictSet::LocalDomChg>& reasonSideFrontier) {
  if (conflictHasRowEntry(reasonSideFrontier)) return;
  BeersInt conflictIndex;
  BeersInt start;
  BeersInt end;
  BeersInt conflictLen = reasonSideFrontier.size();
  std::set<std::pair<BeersInt, BeersInt>>::iterator it;
  if (freeSpaces_.empty() ||
      (it = freeSpaces_.lower_bound(
           std::make_pair(conflictLen, BeersInt{-1}))) == freeSpaces_.end()) {
    start = conflictEntries_.size();
    end = start + conflictLen;

    conflictEntries_.resize(end);
  } else {
    std::pair<BeersInt, BeersInt> freeslot = *it;
    freeSpaces_.erase(it);

    start = freeslot.second;
    end = start + conflictLen;
    // if the space was not completely occupied, we register the remainder of
    // it again in the priority queue
    if (freeslot.first > conflictLen) {
      freeSpaces_.emplace(freeslot.first - conflictLen, end);
    }
  }

  // register the range of entries for this conflict with a reused or a new
  // index
  if (deletedConflicts_.empty()) {
    conflictIndex = conflictRanges_.size();
    conflictRanges_.emplace_back(start, end);
    ages_.resize(conflictRanges_.size());
    modification_.resize(conflictRanges_.size());
    ageResetWhileLocked_.resize(conflictRanges_.size());
  } else {
    conflictIndex = deletedConflicts_.back();
    deletedConflicts_.pop_back();
    conflictRanges_[conflictIndex].first = start;
    conflictRanges_[conflictIndex].second = end;
  }

  ageResetWhileLocked_[conflictIndex].store(0, std::memory_order_relaxed);
  modification_[conflictIndex] += 1;
  ages_[conflictIndex] = 0;
  ageDistribution_[ages_[conflictIndex]] += 1;

  BeersInt i = start;
  const std::vector<BeersDomainChange>& domchgStack_ =
      domain.getDomainChangeStack();
  double feastol = domain.feastol();
  for (const BeersDomain::ConflictSet::LocalDomChg& domchg :
       reasonSideFrontier) {
    assert(i < end);
    assert(domchg.pos >= 0);
    assert(domchg.pos < (BeersInt)domchgStack_.size());
    conflictEntries_[i] = domchg.domchg;
    if (domain.variableType(conflictEntries_[i].column) ==
        BeersVarType::kContinuous) {
      if (conflictEntries_[i].boundtype == BeersBoundType::kLower)
        conflictEntries_[i].boundval += feastol;
      else
        conflictEntries_[i].boundval -= feastol;
    }
    ++i;
  }

  domain.debugCheckStoredConflict(conflictEntries_.data() + start, end - start);

  for (BeersDomain::ConflictPoolPropagation* conflictProp : propagationDomains)
    conflictProp->conflictAdded(conflictIndex);
}

void BeersConflictPool::addReconvergenceCut(
    const BeersDomain& domain,
    const std::set<BeersDomain::ConflictSet::LocalDomChg>&
        reconvergenceFrontier,
    const BeersDomainChange& reconvergenceDomchg) {
  // Same net as addConflictCut, plus the cut's head, which is stored as
  // flip(reconvergenceDomchg) and is meaningless for a row change.
  if (reconvergenceDomchg.isRow || conflictHasRowEntry(reconvergenceFrontier))
    return;
  BeersInt conflictIndex;
  BeersInt start;
  BeersInt end;
  BeersInt conflictLen = reconvergenceFrontier.size() + 1;
  std::set<std::pair<BeersInt, BeersInt>>::iterator it;
  if (freeSpaces_.empty() ||
      (it = freeSpaces_.lower_bound(
           std::make_pair(conflictLen, BeersInt{-1}))) == freeSpaces_.end()) {
    start = conflictEntries_.size();
    end = start + conflictLen;

    conflictEntries_.resize(end);
  } else {
    std::pair<BeersInt, BeersInt> freeslot = *it;
    freeSpaces_.erase(it);

    start = freeslot.second;
    end = start + conflictLen;
    // if the space was not completely occupied, we register the remainder of
    // it again in the priority queue
    if (freeslot.first > conflictLen) {
      freeSpaces_.emplace(freeslot.first - conflictLen, end);
    }
  }

  // register the range of entries for this conflict with a reused or a new
  // index
  if (deletedConflicts_.empty()) {
    conflictIndex = conflictRanges_.size();
    conflictRanges_.emplace_back(start, end);
    ages_.resize(conflictRanges_.size());
    modification_.resize(conflictRanges_.size());
    ageResetWhileLocked_.resize(conflictRanges_.size());
  } else {
    conflictIndex = deletedConflicts_.back();
    deletedConflicts_.pop_back();
    conflictRanges_[conflictIndex].first = start;
    conflictRanges_[conflictIndex].second = end;
  }

  ageResetWhileLocked_[conflictIndex].store(0, std::memory_order_relaxed);
  modification_[conflictIndex] += 1;
  ages_[conflictIndex] = 0;
  ageDistribution_[ages_[conflictIndex]] += 1;

  BeersInt i = start;
  const std::vector<BeersDomainChange>& domchgStack_ =
      domain.getDomainChangeStack();
  assert(i < end);
  conflictEntries_[i++] = domain.flip(reconvergenceDomchg);
  double feastol = domain.feastol();
  for (const BeersDomain::ConflictSet::LocalDomChg& domchg :
       reconvergenceFrontier) {
    assert(i < end);
    assert(domchg.pos >= 0);
    assert(domchg.pos < (BeersInt)domchgStack_.size());
    conflictEntries_[i] = domchg.domchg;
    if (domain.variableType(conflictEntries_[i].column) ==
        BeersVarType::kContinuous) {
      if (conflictEntries_[i].boundtype == BeersBoundType::kLower)
        conflictEntries_[i].boundval += feastol;
      else
        conflictEntries_[i].boundval -= feastol;
    }
    ++i;
  }

  // entry 0 is flip(reconvergenceDomchg), written above without the
  // continuous weakening the loop applies -- flip() already moved it.
  domain.debugCheckStoredConflict(conflictEntries_.data() + start, end - start,
                                  1);

  for (BeersDomain::ConflictPoolPropagation* conflictProp : propagationDomains)
    conflictProp->conflictAdded(conflictIndex);
}

void BeersConflictPool::removeConflict(BeersInt conflict) {
  for (BeersDomain::ConflictPoolPropagation* conflictProp : propagationDomains)
    conflictProp->conflictDeleted(conflict);

  if (ages_[conflict] >= 0) {
    ageDistribution_[ages_[conflict]] -= 1;
    ages_[conflict] = -1;
  }

  BeersInt start = conflictRanges_[conflict].first;
  BeersInt end = conflictRanges_[conflict].second;

  // register the space of the deleted row and the index so that it can be
  // reused
  deletedConflicts_.push_back(conflict);
  freeSpaces_.emplace(end - start, start);

  // set the range to -1,-1 to indicate a deleted row
  conflictRanges_[conflict].first = -1;
  conflictRanges_[conflict].second = -1;
  ++modification_[conflict];
}

void BeersConflictPool::performAging(const bool thread_safe) {
  if (age_lock_) return;
  BeersInt conflictMaxIndex = conflictRanges_.size();
  BeersInt agelim = agelim_;
  BeersInt numActiveConflicts = getNumConflicts();
  while (agelim > 5 && numActiveConflicts > softlimit_) {
    numActiveConflicts -= ageDistribution_[agelim];
    --agelim;
  }

  for (BeersInt i = 0; i != conflictMaxIndex; ++i) {
    if (ages_[i] < 0) continue;
    if (thread_safe &&
        ageResetWhileLocked_[i].load(std::memory_order_relaxed) == 1)
      resetAge(i);

    ageDistribution_[ages_[i]] -= 1;
    ages_[i] += 1;
    ageResetWhileLocked_[i].store(0, std::memory_order_relaxed);

    if (ages_[i] > agelim) {
      ages_[i] = -1;
      removeConflict(i);
    } else
      ageDistribution_[ages_[i]] += 1;
  }
}

void BeersConflictPool::addConflictFromOtherPool(
    const BeersDomainChange* conflictEntries, const BeersInt conflictLen) {
  // Worker sync copies entries verbatim, so it would carry a row entry across
  // pools untouched; same net as addConflictCut.
  for (BeersInt i = 0; i != conflictLen; ++i)
    if (conflictEntries[i].isRow) return;
  BeersInt conflictIndex;
  BeersInt start;
  BeersInt end;
  std::set<std::pair<BeersInt, BeersInt>>::iterator it;
  if (freeSpaces_.empty() ||
      (it = freeSpaces_.lower_bound(
           std::make_pair(conflictLen, BeersInt{-1}))) == freeSpaces_.end()) {
    start = conflictEntries_.size();
    end = start + conflictLen;

    conflictEntries_.resize(end);
  } else {
    std::pair<BeersInt, BeersInt> freeslot = *it;
    freeSpaces_.erase(it);

    start = freeslot.second;
    end = start + conflictLen;
    // if the space was not completely occupied, we register the remainder of
    // it again in the priority queue
    if (freeslot.first > conflictLen) {
      freeSpaces_.emplace(freeslot.first - conflictLen, end);
    }
  }

  // register the range of entries for this conflict with a reused or a new
  // index
  if (deletedConflicts_.empty()) {
    conflictIndex = conflictRanges_.size();
    conflictRanges_.emplace_back(start, end);
    ages_.resize(conflictRanges_.size());
    modification_.resize(conflictRanges_.size());
    ageResetWhileLocked_.resize(conflictRanges_.size());
  } else {
    conflictIndex = deletedConflicts_.back();
    deletedConflicts_.pop_back();
    conflictRanges_[conflictIndex].first = start;
    conflictRanges_[conflictIndex].second = end;
  }

  ageResetWhileLocked_[conflictIndex].store(0, std::memory_order_relaxed);
  modification_[conflictIndex] += 1;
  ages_[conflictIndex] = 0;
  ageDistribution_[ages_[conflictIndex]] += 1;

  for (BeersInt i = 0; i != conflictLen; ++i) {
    assert(start + i < end);
    conflictEntries_[start + i] = conflictEntries[i];
  }

  for (BeersDomain::ConflictPoolPropagation* conflictProp : propagationDomains)
    conflictProp->conflictAdded(conflictIndex);
}

void BeersConflictPool::syncConflictPool(BeersConflictPool& syncpool) {
  BeersInt conflictMaxIndex = conflictRanges_.size();
  for (BeersInt i = 0; i != conflictMaxIndex; ++i) {
    if (ages_[i] < 0) continue;
    BeersInt start = conflictRanges_[i].first;
    BeersInt end = conflictRanges_[i].second;
    assert(start >= 0 && end >= 0);
    // use pointer arithmetic since start equals the number of entries for an
    // empty conflict at the end of the entries
    syncpool.addConflictFromOtherPool(conflictEntries_.data() + start,
                                      end - start);
    removeConflict(i);
  }
  deletedConflicts_.clear();
  freeSpaces_.clear();
  conflictRanges_.clear();
  conflictEntries_.clear();
  modification_.clear();
  ages_.clear();
  ageResetWhileLocked_.clear();
}
