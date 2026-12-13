/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/BeersDebugSol.h; modified for Beers.
/**@file mip/BeersDebugSol.h
 * @brief Debug solution for MIP solver
 */

#ifndef BEERS_DEBUG_SOL_H_
#define BEERS_DEBUG_SOL_H_

class BeersDomain;
class BeersMipSolver;
class BeersLp;
class BeersLpRelaxation;

#include <set>
#include <vector>

#include "mip/BeersCliqueTable.h"
#include "mip/BeersDomain.h"

#ifdef BEERS_DEBUGSOL

#include <unordered_map>

struct BeersDebugSol {
  const BeersMipSolver* mipsolver;
  double debugSolObjective;
  std::vector<double> debugOrigSolution;
  std::vector<double> debugSolution;
  // Activity of the debug solution on every row of the CURRENT model, so that
  // row-typed domain changes (the row-active complementarity branchings) can
  // be judged exactly like column ones.  Without it those changes could not be
  // evaluated at all, which is why they used to be skipped wholesale -- and
  // that in turn forced the hasRowChangeOnStack() amnesties that disabled this
  // whole instrument for every node below the first row branch.
  std::vector<double> debugSolRowActivity;
  bool debugSolActive;
  std::unordered_map<const BeersDomain*, std::multiset<BeersDomainChange>>
      conflictingBounds;

  BeersDebugSol(BeersMipSolver& mipsolver);

  // Rebuild debugSolRowActivity when the model's row count no longer matches
  // it (presolve, a restart, or appended SD root rows).  Cheap no-op otherwise.
  void ensureRowActivities();

  // Debug-solution activity on `row`, false when it cannot be evaluated in the
  // current space (mismatched dimensions, or a row index past the model).
  bool rowActivity(BeersInt row, double& activity);

  void newIncumbentFound();

  void activate();

  void shrink(const std::vector<BeersInt>& newColIndex);

  void registerDomain(const BeersDomain& domain);

  void boundChangeAdded(const BeersDomain& domain,
                        const BeersDomainChange& domchg,
                        bool branching = false);

  void boundChangeRemoved(const BeersDomain& domain,
                          const BeersDomainChange& domchg);

  void resetDomain(const BeersDomain& domain);

  void nodePruned(const BeersDomain& localdomain);

  void checkCut(const BeersInt* Rindex, const double* Rvalue, BeersInt Rlen,
                double rhs);

  void checkRow(const BeersInt* Rindex, const double* Rvalue, BeersInt Rlen,
                double Rlower, double Rupper);

  void checkRowAggregation(const BeersLpRelaxation& lp, const BeersInt* Rindex,
                           const double* Rvalue, BeersInt Rlen);

  void checkClique(const BeersCliqueTable::CliqueVar* clq, BeersInt clqlen);

  void checkVub(BeersInt col, BeersInt vubcol, double vubcoef,
                double vubconstant) const;

  void checkVlb(BeersInt col, BeersInt vlbcol, double vlbcoef,
                double vlbconstant) const;

  void checkConflictReasonFrontier(
      const std::set<BeersDomain::ConflictSet::LocalDomChg>& reasonSideFrontier,
      const std::vector<BeersDomainChange>& domchgstack) const;

  void checkConflictReconvergenceFrontier(
      const std::set<BeersDomain::ConflictSet::LocalDomChg>&
          reconvergenceFrontier,
      const BeersDomain::ConflictSet::LocalDomChg& reconvDomchgPos,
      const std::vector<BeersDomainChange>& domchgstack) const;

  // Checks the conflict as it is actually STORED, which the frontier checks
  // above cannot: they run in computeCuts BEFORE BeersConflictPool rewrites
  // the bound values (the +-feastol weakening for continuous columns).  A
  // clause is valid only if the reference solution violates at least one of
  // its entries; if every entry is satisfied, the clause excludes the
  // optimum.  Without this nothing in the codebase ever inspected a stored
  // clause -- `grep debugSolution BeersConflictPool.cpp` had no hits.
  // numUnweakenedLeading: how many LEADING entries must be compared EXACTLY,
  // because flip() has already moved them by feastol (1 for a reconvergence
  // cut's flipped head, 0 otherwise).  Deliberately not phrased as "entries
  // the pool did not weaken": integral entries are not weakened either, yet
  // they still want the feastol slack, which matches
  // checkConflictReasonFrontier and absorbs rounding in a solution file.
  void checkStoredConflict(const BeersDomainChange* entries, BeersInt len,
                           BeersInt numUnweakenedLeading = 0) const;
};

#else
struct BeersDebugSol {
  BeersDebugSol(BeersMipSolver&) {}

  void ensureRowActivities() const {}

  bool rowActivity(BeersInt, double&) const { return false; }

  void newIncumbentFound() const {}

  void activate() const {}

  void shrink(const std::vector<BeersInt>&) const {}

  void registerDomain(const BeersDomain&) const {}

  void boundChangeAdded(const BeersDomain&, const BeersDomainChange&,
                        bool = false) const {}

  void boundChangeRemoved(const BeersDomain&, const BeersDomainChange&) const {}

  void resetDomain(const BeersDomain&) const {}

  void nodePruned(const BeersDomain&) const {}

  void checkCut(const BeersInt*, const double*, BeersInt, double) const {}

  void checkRow(const BeersInt*, const double*, BeersInt, double,
                double) const {}

  void checkRowAggregation(const BeersLpRelaxation&, const BeersInt*,
                           const double*, BeersInt) const {}

  void checkClique(const BeersCliqueTable::CliqueVar*, BeersInt) const {}

  void checkVub(BeersInt, BeersInt, double, double) const {}

  void checkVlb(BeersInt, BeersInt, double, double) const {}

  void checkConflictReasonFrontier(
      const std::set<BeersDomain::ConflictSet::LocalDomChg>&,
      const std::vector<BeersDomainChange>&) const {}

  void checkConflictReconvergenceFrontier(
      const std::set<BeersDomain::ConflictSet::LocalDomChg>&,
      const BeersDomain::ConflictSet::LocalDomChg&,
      const std::vector<BeersDomainChange>&) const {}

  void checkStoredConflict(const BeersDomainChange*, BeersInt,
                           BeersInt = 0) const {}
};
#endif

#endif
