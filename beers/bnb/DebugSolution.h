// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsDebugSol.h; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/DebugSolution.h
 * @brief Debug solution for MIP solver
 */

#ifndef BEERS_BNB_DEBUG_SOLUTION_H_
#define BEERS_BNB_DEBUG_SOLUTION_H_

class VariableDomain;
class BranchAndBound;
class HighsLp;
class LpRelaxation;

#include <set>
#include <vector>

#include "mip/HighsCliqueTable.h"
#include "beers/bnb/VariableDomain.h"

#ifdef HIGHS_DEBUGSOL

#include <unordered_map>

struct DebugSolution {
  const BranchAndBound* mipsolver;
  double debugSolObjective;
  std::vector<double> debugOrigSolution;
  std::vector<double> debugSolution;
  // Activity of the debug solution on every row of the CURRENT model, so that
  // row-typed domain changes (the row-active complementarity branchings) can
  // be judged exactly like column ones.  Without it those changes could not be
  // evaluated at all and would have to be skipped wholesale, which would
  // disable this whole instrument for every node below the first row branch.
  std::vector<double> debugSolRowActivity;
  bool debugSolActive;
  std::unordered_map<const VariableDomain*, std::multiset<DomainChange>>
      conflictingBounds;

  DebugSolution(BranchAndBound& mipsolver);

  // Rebuild debugSolRowActivity when the model's row count no longer matches
  // it (presolve, a restart, or appended SD root rows).  Cheap no-op otherwise.
  void ensureRowActivities();

  // Debug-solution activity on `row`, false when it cannot be evaluated in the
  // current space (mismatched dimensions, or a row index past the model).
  bool rowActivity(HighsInt row, double& activity);

  void newIncumbentFound();

  void activate();

  void shrink(const std::vector<HighsInt>& newColIndex);

  void registerDomain(const VariableDomain& domain);

  void boundChangeAdded(const VariableDomain& domain,
                        const DomainChange& domchg,
                        bool branching = false);

  void boundChangeRemoved(const VariableDomain& domain,
                          const DomainChange& domchg);

  void resetDomain(const VariableDomain& domain);

  void nodePruned(const VariableDomain& localdomain,
                  double cutoff = kHighsInf);

  void checkCut(const HighsInt* Rindex, const double* Rvalue, HighsInt Rlen,
                double rhs);

  void checkRow(const HighsInt* Rindex, const double* Rvalue, HighsInt Rlen,
                double Rlower, double Rupper);

  void checkRowAggregation(const LpRelaxation& lp, const HighsInt* Rindex,
                           const double* Rvalue, HighsInt Rlen);

  void checkClique(const HighsCliqueTable::CliqueVar* clq, HighsInt clqlen);

  void checkVub(HighsInt col, HighsInt vubcol, double vubcoef,
                double vubconstant) const;

  void checkVlb(HighsInt col, HighsInt vlbcol, double vlbcoef,
                double vlbconstant) const;

  void checkConflictReasonFrontier(
      const std::set<VariableDomain::ConflictSet::LocalDomChg>& reasonSideFrontier,
      const std::vector<DomainChange>& domchgstack) const;

  void checkConflictReconvergenceFrontier(
      const std::set<VariableDomain::ConflictSet::LocalDomChg>&
          reconvergenceFrontier,
      const VariableDomain::ConflictSet::LocalDomChg& reconvDomchgPos,
      const std::vector<DomainChange>& domchgstack) const;

  // Checks the conflict as it is actually STORED, which the frontier checks
  // above cannot: they run in computeCuts BEFORE HighsConflictPool rewrites
  // the bound values (the +-feastol weakening for continuous columns).  A
  // clause is valid only if the reference solution violates at least one of
  // its entries; if every entry is satisfied, the clause excludes the
  // optimum.  Nothing else in the codebase inspects a stored clause.
  // numUnweakenedLeading: how many LEADING entries must be compared EXACTLY,
  // because flip() has already moved them by feastol (1 for a reconvergence
  // cut's flipped head, 0 otherwise).  Deliberately not phrased as "entries
  // the pool did not weaken": integral entries are not weakened either, yet
  // they still want the feastol slack, which matches
  // checkConflictReasonFrontier and absorbs rounding in a solution file.
  void checkStoredConflict(const DomainChange* entries, HighsInt len,
                           HighsInt numUnweakenedLeading = 0) const;
};

#else
struct DebugSolution {
  DebugSolution(BranchAndBound&) {}

  void ensureRowActivities() const {}

  bool rowActivity(HighsInt, double&) const { return false; }

  void newIncumbentFound() const {}

  void activate() const {}

  void shrink(const std::vector<HighsInt>&) const {}

  void registerDomain(const VariableDomain&) const {}

  void boundChangeAdded(const VariableDomain&, const DomainChange&,
                        bool = false) const {}

  void boundChangeRemoved(const VariableDomain&, const DomainChange&) const {}

  void resetDomain(const VariableDomain&) const {}

  void nodePruned(const VariableDomain&, double = kHighsInf) const {}

  void checkCut(const HighsInt*, const double*, HighsInt, double) const {}

  void checkRow(const HighsInt*, const double*, HighsInt, double,
                double) const {}

  void checkRowAggregation(const LpRelaxation&, const HighsInt*,
                           const double*, HighsInt) const {}

  void checkClique(const HighsCliqueTable::CliqueVar*, HighsInt) const {}

  void checkVub(HighsInt, HighsInt, double, double) const {}

  void checkVlb(HighsInt, HighsInt, double, double) const {}

  void checkConflictReasonFrontier(
      const std::set<VariableDomain::ConflictSet::LocalDomChg>&,
      const std::vector<DomainChange>&) const {}

  void checkConflictReconvergenceFrontier(
      const std::set<VariableDomain::ConflictSet::LocalDomChg>&,
      const VariableDomain::ConflictSet::LocalDomChg&,
      const std::vector<DomainChange>&) const {}

  void checkStoredConflict(const DomainChange*, HighsInt,
                           HighsInt = 0) const {}
};
#endif

#endif
