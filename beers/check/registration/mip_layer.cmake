# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

# ---------------------------------------------------------------------------
# MIP layer
#
# Fixes and limits of the vendored MIP and presolve layer, checked on their
# own models.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

# HiGHS simplex and HFactor fixes (HiGHS #3353, #3352 + #3354)
# under bilevel_simplex_solver=highs: dual phase 1 does not use phase 2's
# free-variable list, and a column's minimum pivot respects the absolute
# pivot tolerance.
beers_test_executable(beers-test-builtin-simplex-fixes
  TestBuiltinSimplexFixes.cpp
  DEFINITIONS
    BEERS_ISSUE2300_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-2300.mps")
beers_test(NAME beers_unit_builtin_simplex_fixes COMMAND beers-test-builtin-simplex-fixes)
# Presolve robustness fixes (HiGHS #3261, #3270, #3367,
# #3385, #3392, #3472, #3566, #3580, #3889): HiGHS's regression
# models must presolve fully, reach the right status and not read stale data.
beers_test_executable(beers-test-presolve-robustness
  TestPresolveRobustness.cpp
  DEFINITIONS
    BEERS_ISSUE3359_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/3359.mps"
    BEERS_DOMINATED_COLS_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/dominated-cols-container-overflow.mps")
beers_test(NAME beers_unit_presolve_robustness COMMAND beers-test-presolve-robustness)
# The lambda-probe gates' work unit (VariableDomain::getScanWork)
beers_test_executable(beers-test-scan-work TestScanWork.cpp)
beers_test(NAME beers_unit_scan_work COMMAND beers-test-scan-work)
# Domain, presolve and cut fixes (HiGHS #3357, #3575, #3772, #3838, #3985):
# branching marks kept while symmetry is active, row sides compared with
# activities in double-double, the activity updates tested against the
# node-local row bounds, no presolve fixing of columns whose bounds are apart,
# implications of fixed binaries applied without recursing along the whole
# chain and the transformed LP's bound distances read after the clean-up of
# the variable bounds.
beers_test_executable(beers-test-domain-search-fixes TestDomainSearchFixes.cpp
  THREADS
  DEFINITIONS
    BEERS_RAND_NUMER_006_MPS="${PROJECT_SOURCE_DIR}/beers/check/instances/mip/rand_numer_006_mr8.mps"
    BEERS_RAND_NUMER_060_MPS="${PROJECT_SOURCE_DIR}/beers/check/instances/mip/rand_numer_060_mr8.mps"
    BEERS_ISSUE3768_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/3768.mps")
beers_test(NAME beers_unit_domain_search_fixes
  COMMAND beers-test-domain-search-fixes)
# Search, MIP start and option fixes (HiGHS #3135, #3523, #3492,
# #3456, #3375, #3428): a feasible start of a model presolve calls
# infeasible, the start's objective in the presolved model, user
# solutions compared in the presolved space, analytic-centre fixings from
# a centred point only, moved options and the transpose of a matrix with
# spare capacity.
beers_test_executable(beers-test-search-start-ipx TestSearchStartIpx.cpp
  DEFINITIONS
    BEERS_ISSUE3451_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3451.mps")
beers_test(NAME beers_unit_search_start_ipx COMMAND beers-test-search-start-ipx)
# Tiny coefficients on big domains (HiGHS #3507 with #3223): the
# LP aggregator drops a term only when it is negligible over the column's
# global domain; issue-3478.lp had a wrong optimum from invalid cuts.
beers_test_executable(beers-test-tiny-coefficients TestTinyCoefficients.cpp
  DEFINITIONS
    BEERS_ISSUE3478_LP="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3478.lp")
beers_test(NAME beers_unit_tiny_coefficients COMMAND beers-test-tiny-coefficients)
# Presolve and postsolve fixes for wrong results (HiGHS #3234,
# #3260, #3268, #3276, #3285, #3290, #3332, #3411, #3468, #3248, #3313,
# #3714, #3786, #3819, #3883, the dual fixing part of #2962):
# HiGHS's regression models must reach the right status, objective and
# postsolved duals.
beers_test_executable(beers-test-presolve-wrong-results
  TestPresolveWrongResults.cpp
  DEFINITIONS
    BEERS_ISSUE2900_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-2900.mps"
    BEERS_ISSUE3461_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3461.mps")
beers_test(NAME beers_unit_presolve_wrong_results COMMAND beers-test-presolve-wrong-results)
# Dual-fixing substitution (HiGHS #3404, the early exit only): a column
# with one down-lock row is substituted by a binary of that row; on a row
# without an integer column it is not, and the presolved models and optima
# of both cases are the stored ones.
beers_test_executable(beers-test-dual-fix-substitution TestDualFixSubstitution.cpp)
beers_test(NAME beers_unit_dual_fix_substitution COMMAND beers-test-dual-fix-substitution)
# Conflict propagation through the watched literals (HiGHS
# #3571): a stored conflict propagates when a later bound change activates
# a watched literal, not only at the moment it is added, and the second
# watch of a conflict added with one open literal is an active literal.
beers_test_executable(beers-test-conflict-watch TestConflictWatch.cpp)
beers_test(NAME beers_unit_conflict_watch COMMAND beers-test-conflict-watch)
# Conflict analysis relaxes the bounds of an explanation as far as the
# proof allows; the activity bookkeeping is exact and each relaxed bound is
# rounded towards the original bound, so no stored conflict cuts off a point
# that satisfies the proof (VariableDomain::ConflictSet::resolveLinearLeq).
beers_test_executable(beers-test-conflict-relax-rounding
  TestConflictRelaxRounding.cpp)
beers_test(NAME beers_unit_conflict_relax_rounding
  COMMAND beers-test-conflict-relax-rounding)
# Validity of learned conflicts (HiGHS #3443, #3275, #3439): the
# conflict frontier keeps the stronger of two relaxed bounds, objective
# explanations with infinite contributions are refused, and an empty last
# conflict synchronises between pools.
beers_test_executable(beers-test-conflict-validity TestConflictValidity.cpp
  DEFINITIONS
    BEERS_ISSUE3433_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3433.mps")
beers_test(NAME beers_unit_conflict_validity COMMAND beers-test-conflict-validity)
# The objective clique partition: a greedy partition by objective weight
# that walks an index of each pivot's cliques when that is cheaper than
# querying the remaining variables and keeps the remaining
# variables in sorted order instead of re-sorting them.  On random clique
# tables: equal to the same greedy rule written with queries only, a valid
# partition, equal to a reference routine without the index (re-sorting
# after each partition) where weights are distinct and close to its
# partition count where they tie.  Also checks the routine's time-limit
# stop directly: a limit that has run out
# before or during the partition gives the trivial partition, no limit
# the full one.
beers_test_executable(beers-test-clique-partition TestCliquePartition.cpp)
# The stop checks compare wall-clock times: a 0.01 s limit, and a control
# that must take more than five times that.
beers_test(NAME beers_unit_clique_partition COMMAND beers-test-clique-partition
  TIMING)
# Variable bounds from rows in the clique table's extraction: on one row per
# case (upper and lower bounds, complemented columns, a general integer, an
# infinite bound, two pairs within a few units in the last place of the
# tie) the store holds exactly the stored bounds.
beers_test_executable(beers-test-clique-var-bounds TestCliqueVarBounds.cpp)
beers_test(NAME beers_unit_clique_var_bounds COMMAND beers-test-clique-var-bounds)
# Validity of cuts and domain reductions (HiGHS #3177, #3179,
# #3220, #3320, #3540, #3241 with #3474 and #3481): redundant variable
# bounds and per-path bound substitutions in the cut transformation, the
# last member of an equality clique, rounded integer bounds, duplicate
# size-two cliques and lurking bounds on huge integer bounds.
beers_test_executable(beers-test-cut-domain-validity TestCutDomainValidity.cpp
  DEFINITIONS
    BEERS_ISSUE3170_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3170.mps"
    BEERS_ISSUE3171_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3171.mps")
beers_test(NAME beers_unit_cut_domain_validity COMMAND beers-test-cut-domain-validity)
# HiGHS's large-int-bounds model (minimum 9, integer bounds up to
# 4.41e18) with both simplex solvers and four seeds.  Recomputed row and
# cut activities that round each coefficient-times-bound product to double
# carry an error through bound tightening, and propagation prunes the
# optimum (Optimal 1499 or 2903).
beers_test_executable(beers-test-large-int-bounds TestLargeIntBounds.cpp
  DEFINITIONS
    BEERS_LARGE_INT_BOUNDS_LP="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/large-int-bounds.lp")
beers_test(NAME beers_unit_large_int_bounds COMMAND beers-test-large-int-bounds
  TIMEOUT 600)
# The same with presolve off: a cut that complements a column
# at a bound of about 1.06e10 loses up to 9.5e-7 of its right-hand side to
# double rounding between the bound substitution and its reversal unless
# the side is kept in double-double, and then cuts off the optimum
# (Optimal 16 or 12).
beers_test(NAME beers_unit_large_int_bounds_presolve_off
  COMMAND beers-test-large-int-bounds off
  TIMEOUT 600)
# Symmetry detection's initial refinement stops at the time limit
# (HighsSymmetryDetection::partitionRefinement).  Asserts the stop's
# log line, kTimeLimit, a wall time within 5 s + 5 s, no presolve stop and
# no simplex iteration.  The 160000-binary chain with a cost period of 10
# makes the unchecked refinement 222-337 s on an i7-11700K, over 20x the
# bound, while the phases before it take 1.0-1.5 s; without the check the log line
# is missing and the overrun assertion or the 60 s timeout fails.  Also
# checks the same stop in the search task (HighsSymmetryDetection::run)
# directly on a 60 x 60 grid: a stop that fires ends the search with no
# symmetries, one that never fires gives the same generators as none.
beers_test_executable(beers-test-symmetry-time-limit TestSymmetryTimeLimit.cpp
  THREADS)
beers_test(NAME beers_unit_symmetry_time_limit
           COMMAND beers-test-symmetry-time-limit
  TIMEOUT 60 TIMING)
# Presolve's dependent-equations search, one test per part:
# "agree" presolves 1800 random equations, 20 of them sums of two others,
# at time limits of 60 s and 1e6 s and asserts both remove the 20 rows
# and agree; "work-limit" presolves a cycle of 1e6 equations whose search
# needs about ten times the work limit and asserts the search stops there,
# presolve returns ok and no row is removed; "deadline" solves the cycle
# under a 1.8 s time limit and asserts the time-limit status, no simplex
# iteration and an unchanged model, plus presolve's time-limit report when
# the stop falls in the search.  Each takes a few seconds in Release.
beers_test_executable(beers-test-dependent-equations-work
  TestDependentEquationsWork.cpp)
beers_test(NAME beers_unit_dependent_equations_agree
           COMMAND beers-test-dependent-equations-work agree
  TIMEOUT 120)
beers_test(NAME beers_unit_dependent_equations_work_limit
           COMMAND beers-test-dependent-equations-work work-limit
  TIMEOUT 120)
beers_test(NAME beers_unit_dependent_equations_deadline
           COMMAND beers-test-dependent-equations-work deadline
  TIMEOUT 120 TIMING)
# Two presolve loops stop at the time limit, one test each:
# the column loops that call colPresolve (singletonCol) on binaries in
# pair cliques plus one dense knapsack row, 3 s limit, and
# enumerateSolutions on a feasible model of groups of 8 binaries plus a
# tight dense knapsack row, 2 s limit.  Each asserts the dev-level stop
# line of its loop and none of the other stops, kTimeLimit with "Presolve:
# Time limit reached", a wall time within 8 s (columns) or 3 s
# (enumeration), and no simplex iteration.  The enumeration test also runs
# presolve() alone and asserts that the presolved model keeps every
# column the interrupted row would have fixed (its results are dropped)
# and lost some that finished rows fixed.  No reduction comes before the
# enumeration, so finaliseProbing applies the fixings at a reduction count
# of 0, where a clock read could stop it after its first column; after a
# time-limit stop it applies everything without one.  Unchecked (check
# disabled), the tests run over 60 s and 17 s in a Release build on an
# i7-11700K, over 5x their bounds.
beers_test_executable(beers-test-presolve-time-limit TestPresolveTimeLimit.cpp)
beers_test(NAME beers_unit_presolve_time_limit_columns
           COMMAND beers-test-presolve-time-limit columns
  TIMEOUT 60 TIMING)
beers_test(NAME beers_unit_presolve_time_limit_enumeration
           COMMAND beers-test-presolve-time-limit enumeration
  TIMEOUT 60 TIMING)
# Row scaling in presolve (the scaleStoredRow part of HiGHS #3286): a
# negative scale negates and swaps the row's explicit dual bounds.  The final
# scaling of the model puts no entry at or below small_matrix_value.
beers_test_executable(beers-test-presolve-row-scaling
  TestPresolveRowScaling.cpp)
beers_test(NAME beers_unit_presolve_row_scaling
           COMMAND beers-test-presolve-row-scaling)
# When the dual of a follower row counts as zero: the weights of the pairs, the
# scale of a presolved column, the verdict in the original space.
beers_test_executable(beers-test-row-pair-dual-weight
  TestRowPairDualWeight.cpp)
beers_test(NAME beers_unit_row_pair_dual_weight
           COMMAND beers-test-row-pair-dual-weight
             "${BEERS_INSTANCE_ROOT}/synthetic/synth_row_dual_tiny")
# The slack within the tolerance that presolve may ignore in a row.
beers_test_executable(beers-test-presolve-row-slack TestPresolveRowSlack.cpp)
beers_test(NAME beers_unit_presolve_row_slack
           COMMAND beers-test-presolve-row-slack)
# The rounding errors that the scratch bounds of the complementarity presolve
# carry, against the same bounds in about twice the precision.
beers_test_executable(beers-test-scratch-bound-rounding
  TestScratchBoundRounding.cpp)
beers_test(NAME beers_unit_scratch_bound_rounding
           COMMAND beers-test-scratch-bound-rounding)
# A doubleton equation hands the bounds of the deleted column on, without a
# tolerance, and postsolve knows them.
beers_test_executable(beers-test-presolve-doubleton-bound
  TestPresolveDoubletonBound.cpp)
beers_test(NAME beers_unit_presolve_doubleton_bound
           COMMAND beers-test-presolve-doubleton-bound)
# Rows -x - y >= -1 on binaries are negated before probing (from HiGHS
# #3286); a model with pairs and a sub-MIP keep their rows.
beers_test_executable(beers-test-presolve-clique-rows
  TestPresolveCliqueRows.cpp THREADS)
beers_test(NAME beers_unit_presolve_clique_rows
           COMMAND beers-test-presolve-clique-rows)
beers_test_executable(beers-test-strengthen-inequalities
  TestStrengthenInequalities.cpp THREADS)
beers_test(NAME beers_unit_strengthen_inequalities
           COMMAND beers-test-strengthen-inequalities
  TIMEOUT 60)
beers_test_executable(beers-test-candidate-logging TestCandidateLogging.cpp)
beers_test(NAME beers_unit_candidate_logging COMMAND beers-test-candidate-logging)
