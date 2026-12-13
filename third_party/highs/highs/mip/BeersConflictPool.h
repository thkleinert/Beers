/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_CONFLICTPOOL_H_
#define BEERS_CONFLICTPOOL_H_

#include <atomic>
#include <set>
#include <vector>

#include "mip/BeersDomain.h"
#include "util/BeersInt.h"

class BeersConflictPool {
 private:
  BeersInt agelim_;
  BeersInt softlimit_;
  bool age_lock_;
  std::vector<BeersInt> ageDistribution_;
  std::vector<int16_t> ages_;
  std::vector<unsigned> modification_;
  std::deque<std::atomic<uint8_t>> ageResetWhileLocked_;

  std::vector<BeersDomainChange> conflictEntries_;
  std::vector<std::pair<BeersInt, BeersInt>> conflictRanges_;

  /// keep an ordered set of free spaces in the row arrays so that they can be
  /// reused efficiently
  std::set<std::pair<BeersInt, BeersInt>> freeSpaces_;

  /// vector of deleted conflicts so that their indices can be reused
  std::vector<BeersInt> deletedConflicts_;

  std::vector<BeersDomain::ConflictPoolPropagation*> propagationDomains;

 public:
  BeersConflictPool(BeersInt agelim, BeersInt softlimit)
      : agelim_(agelim),
        softlimit_(softlimit),
        age_lock_(false),
        ageDistribution_(),
        ages_(),
        modification_(),
        ageResetWhileLocked_(),
        conflictEntries_(),
        conflictRanges_(),
        freeSpaces_(),
        deletedConflicts_(),
        propagationDomains() {
    ageDistribution_.resize(agelim_ + 1);
  }

  void addConflictCut(const BeersDomain& domain,
                      const std::set<BeersDomain::ConflictSet::LocalDomChg>&
                          reasonSideFrontier);

  void addReconvergenceCut(
      const BeersDomain& domain,
      const std::set<BeersDomain::ConflictSet::LocalDomChg>&
          reconvergenceFrontier,
      const BeersDomainChange& reconvergenceDomchg);

  void removeConflict(BeersInt conflict);

  void performAging(bool thread_safe = false);

  void addConflictFromOtherPool(const BeersDomainChange* conflictEntries,
                                BeersInt conflictLen);

  void syncConflictPool(BeersConflictPool& syncpool);

  void resetAge(BeersInt conflict) {
    if (ages_[conflict] > 0) {
      if (age_lock_) {
        ageResetWhileLocked_[conflict].store(1, std::memory_order_relaxed);
        return;
      }
      ageDistribution_[ages_[conflict]] -= 1;
      ageDistribution_[0] += 1;
      ages_[conflict] = 0;
    }
  }

  void setAgeLimit(BeersInt agelim) {
    agelim_ = agelim;
    ageDistribution_.resize(agelim_ + 1);
  }

  void addPropagationDomain(BeersDomain::ConflictPoolPropagation* domain) {
    propagationDomains.push_back(domain);
  }

  void removePropagationDomain(BeersDomain::ConflictPoolPropagation* domain) {
    for (BeersInt k = propagationDomains.size() - 1; k >= 0; --k) {
      if (propagationDomains[k] == domain) {
        propagationDomains.erase(propagationDomains.begin() + k);
        return;
      }
    }
  }

  const std::vector<BeersDomainChange>& getConflictEntryVector() const {
    return conflictEntries_;
  }

  const std::vector<std::pair<BeersInt, BeersInt>>& getConflictRanges() const {
    return conflictRanges_;
  }

  BeersInt getNumConflicts() const {
    return conflictRanges_.size() - deletedConflicts_.size();
  }

  void setAgeLock(const bool ageLock) { age_lock_ = ageLock; }
};

#endif
