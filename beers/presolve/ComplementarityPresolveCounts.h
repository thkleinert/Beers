// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/presolve/ComplementarityPresolveCounts.h
 * @brief Process-cumulative counts of the complementarity presolve passes
 * that the MIP log reports.
 */
#ifndef BEERS_PRESOLVE_COMPLEMENTARITY_PRESOLVE_COUNTS_H_
#define BEERS_PRESOLVE_COMPLEMENTARITY_PRESOLVE_COUNTS_H_

#include <cstdint>

namespace presolve {

// Process-cumulative counts for the complementarity tighten's scratch FBBT
// pass (Presolver::complScratchFbbt): tighten calls, passes skipped because
// the model exceeds the work budget (kComplFbbtBudget), passes
// skipped by the dry-out latch, and the finite member upper bounds the pass
// committed as hard bounds.  Reporting only (the Compl. presolve row).
void complScratchFbbtCounts(int64_t& calls, int64_t& budget_skips,
                            int64_t& dried_skips, int64_t& member_ub_commits,
                            int64_t& member_ub_suppressed);

// Process-cumulative counts for Presolver::complFreeDualUbPass: free-dual
// upper bounds committed, passes skipped over budget, and its wall time.
// Reporting only (the Compl. presolve row).
void complFreeDualCounts(int64_t& ub_commits, int64_t& budget_skips,
                         double& secs);

}  // namespace presolve

#endif  // BEERS_PRESOLVE_COMPLEMENTARITY_PRESOLVE_COUNTS_H_
