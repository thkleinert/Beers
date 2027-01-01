# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

# ---------------------------------------------------------------------------
# Tree search
#
# Branching, restarts and incumbents, the node queue, the parallel tree and
# the complementarity tree units.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

beers_test_executable(beers-test-sd-root-restart TestSdRootRestart.cpp)
beers_test(NAME beers_unit_sd_root_restart COMMAND beers-test-sd-root-restart)
# The restart decisions of pair models on hand-made inputs
# (TestPairRestartDecisions.cpp): the gate of the incumbent-triggered
# restart (incumbentTriggerDue) and the thresholds of the incumbent cutoff
# check (cutoffCheckIntegersDecide, cutoffCheckPairsDecide,
# cutoffCheckVerdict), each branch and its boundary values.
beers_test_executable(beers-test-pair-restart-decisions
  TestPairRestartDecisions.cpp
  INCLUDE_DIRECTORIES
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
beers_test(NAME beers_unit_pair_restart_decisions
  COMMAND beers-test-pair-restart-decisions)
# The incumbent cutoff check on a hand-built pair model
# (TestIncumbentCutoffCheck.cpp): the test sets the stall flag and the
# incumbent, and the model decides what the check's probe pass resolves, so
# no tree is searched; each case runs seeds 0 to 39.  The cases: the
# trigger on the pass's share of the open pairs (control: without the probe
# LP the pass resolves nothing), the check that keeps the
# tree and takes the pass's column decisions, the stale stall flag after
# them (with its control), the trigger without the flag, and the pass that
# closes the tree on a proof.
beers_test_executable(beers-test-incumbent-cutoff-check
  TestIncumbentCutoffCheck.cpp
  INCLUDE_DIRECTORIES
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
beers_test(NAME beers_unit_incumbent_cutoff_check
  COMMAND beers-test-incumbent-cutoff-check)
# A gain over the incumbent that only the feasibility tolerances make is
# refused; an exact gain of that size and a larger one are taken.  A point
# refused before the original space is not counted as a transform.
beers_test_executable(beers-test-tolerance-sized-gain
  TestToleranceSizedGain.cpp)
beers_test(NAME beers_unit_tolerance_sized_gain
  COMMAND beers-test-tolerance-sized-gain)
# A presolve that empties the model settles the solve only at an objective the
# original model confirms; otherwise the model is solved again without
# presolve (TestSettledPresolve.cpp): presolve's point rejected with, without
# and against an incumbent, repaired to another objective, and beaten by the
# start.
beers_test_executable(beers-test-settled-presolve TestSettledPresolve.cpp)
beers_test(NAME beers_unit_settled_presolve
  COMMAND beers-test-settled-presolve)
# Leaves whose point the original-space check rejects, in models that presolve
# leaves without a pair (derivations in reference_optima.txt).  One unit of an
# integer column is 2e-7 to 5e-7 of the scaled row, so the LP accepts points
# that violate an original row by 1 or 2.  Each at 1, 2 and 4 threads.
# - synth_rejected_leaf: closing the leaf ends the solve Optimal at -8.
# - synth_rejected_root: the root LP's point is rejected and its repair is
#   worse than the optimum; settling the solve at the repair gives -0.5.
# - synth_rejected_leaf_open: presolve fixes x1 at 1, which no solution has,
#   so nothing is left to branch on: the solve ends Unknown (exit code 4) at
#   the optimum, with the leaf's bound.
# - synth_rejected_leaf_unbounded: the same with two integer columns without
#   an upper bound, which no branching on the leaf has to exclude: the limit
#   of these branchings ends the solve.
# Without the heuristics, so that the tree has to find the optimum:
# - synth_rejected_leaf_infeasible: closing the leaf ends the solve
#   Infeasible.
# - synth_rejected_leaf_split: the re-solve at the tight tolerance does not
#   settle the leaf, only branching on an integer column does.
# - synth_rejected_leaf_restart: the tree restarts after a leaf was closed
#   without a proof.  The leaf stays inside the global domain, so the
#   restarted search closes it again and ends Unknown.
set(_no_heuristics --solver-arg=-P --solver-arg=off
  --solver-arg=--no-builtin-root-heur
  --solver-arg=-o --solver-arg=mip_heuristic_effort=0)
# Duality fixing gives the follower (max w, w <= 1) its value, the block bases
# its multipliers, and these models are then solved without such a leaf: both
# are off here, and one run each has them on.
set(_open_follower
  --solver-arg=-o --solver-arg=bilevel_ll_duality_fixing=off
  --solver-arg=-o --solver-arg=bilevel_ll_block_basis=off)
foreach(_threads 1 2 4)
  foreach(_case leaf root)
    beers_instance_test(beers_synth_rejected_${_case}_j${_threads}
      "synthetic/synth_rejected_${_case}" 30
      --relaxation mip-lp --threads ${_threads} --require-optimal
      ${_open_follower})
  endforeach()
  foreach(_case open unbounded)
    beers_instance_test(beers_synth_rejected_leaf_${_case}_j${_threads}
      "synthetic/synth_rejected_leaf_${_case}" 30
      --relaxation mip-lp --threads ${_threads} --expect-exit 4
      ${_open_follower}
      --require "^  Reason +numerical trouble: .*: -p off .option presolve=off.$")
  endforeach()
  foreach(_case infeasible split)
    beers_instance_test(beers_synth_rejected_leaf_${_case}_j${_threads}
      "synthetic/synth_rejected_leaf_${_case}" 30
      --relaxation mip-lp --threads ${_threads} --require-optimal
      ${_no_heuristics} ${_open_follower})
  endforeach()
  beers_instance_test(beers_synth_rejected_leaf_restart_j${_threads}
    "synthetic/synth_rejected_leaf_restart" 30
    --relaxation mip-lp --threads ${_threads} --expect-exit 4
    ${_no_heuristics} ${_open_follower} --require "^Model after restart"
    --require "^  Reason +numerical trouble: ")
endforeach()
beers_instance_test(beers_synth_rejected_leaf_no_heuristics
  "synthetic/synth_rejected_leaf" 30
  --relaxation mip-lp --threads 1 --require-optimal
  ${_no_heuristics} ${_open_follower}
  --require "leaves 1 re-solved tight")
foreach(_case leaf root leaf_open leaf_unbounded leaf_infeasible leaf_split
              leaf_restart)
  beers_instance_test(beers_synth_rejected_${_case}_duality_fixing
    "synthetic/synth_rejected_${_case}" 30
    --relaxation mip-lp --threads 1 --require-optimal
    --require "Duality fixings")
endforeach()
# Presolve fixes a dominated column at 0 that PADM's point, an optimum, has at
# 1: the point's image in the presolved model is infeasible.  The point is
# stored as it is and is the final incumbent.
beers_instance_test(beers_synth_dominated_incumbent
  "synthetic/synth_dominated_incumbent" 30
  --relaxation mip-lp --threads 1 --require-optimal --solver-arg=-V
  --forbid "untransformed violations"
  --require "^ +PADM .*final incumbent")
# The report of a solve that ends Unknown (TestUnsettledLeafReport.cpp): one
# Reason row for a leaf whose point the original model rejects, with the hint
# at presolve only if presolve is on, and none for another cause.
beers_test_executable(beers-test-unsettled-leaf-report
  TestUnsettledLeafReport.cpp)
beers_test(NAME beers_unit_unsettled_leaf_report
  COMMAND beers-test-unsettled-leaf-report)
# The report of a solve whose incumbent the final checks refute, by the instance
# or by a complementarity (TestRefutedPointReport.cpp): "Numerical trouble", one
# Reason row, no bound, no gap and no solution.
beers_test_executable(beers-test-refuted-point-report
  TestRefutedPointReport.cpp)
beers_test(NAME beers_unit_refuted_point_report
  COMMAND beers-test-refuted-point-report)
# The cutoff of an integral objective under an incumbent whose objective no
# point of the presolved model has (TestIncumbentOutsideModel.cpp): the best
# value below it stays in the search.  Control: an incumbent on such a value.
beers_test_executable(beers-test-incumbent-outside-model
  TestIncumbentOutsideModel.cpp)
beers_test(NAME beers_unit_incumbent_outside_model
  COMMAND beers-test-incumbent-outside-model)
# Two root solves keep to the solve's limits (TestRootSolveLimits.cpp):
# the analytic centre's interior point solve on a random LP with 600000
# columns (52 s without a limit) ends within its 2 s limit plus 5 s with
# kTimeLimit and no centre stored (control: a small LP without a limit
# gets a centre); a user interrupt before the plain LP of the second
# root-heuristic seed skips it (control: solved without one); a restart
# drops that LP's optimum.  About 3 s and 1 GB.
beers_test_executable(beers-test-root-solve-limits TestRootSolveLimits.cpp)
beers_test(NAME beers_unit_root_solve_limits COMMAND beers-test-root-solve-limits
  TIMEOUT 120 TIMING)

# The root's dual lower bounds under the cutoff (TestRootDualBounds.cpp):
# on min y s.t. lambda + y >= 4 with the pair x lambda = 0, the cutoff
# y <= 1 raises lambda's lower bound to its minimum 3 (the root LP has
# lambda at 4); without an incumbent nothing changes.
beers_test_executable(beers-test-root-dual-bounds TestRootDualBounds.cpp)
beers_test(NAME beers_unit_root_dual_bounds COMMAND beers-test-root-dual-bounds)

# The root LP evaluation re-solves after a batch of row pins that changes
# no column bound (TestRootRowPinResolve.cpp): on min x + 2 y s.t.
# 2 x + 2 y >= 1 the pinned side 3 reaches the LP and its objective rises
# from 0.5 to 1.5.  Control: a column change re-solves it as well.
beers_test_executable(beers-test-root-row-pin-resolve
  TestRootRowPinResolve.cpp)
beers_test(NAME beers_unit_root_row_pin_resolve
  COMMAND beers-test-root-row-pin-resolve)

# A backtracked trial leaves no column or row pending for the LP
# (TestTrialChangedLists.cpp): a lambda probe pass that pins nothing and the
# probing of a binary column on the global domain each pin a row by pair
# propagation inside a trial and undo it.  Control: a plain backtrack of
# such a trial leaves the row on the changed-rows list.
beers_test_executable(beers-test-trial-changed-lists TestTrialChangedLists.cpp)
beers_test(NAME beers_unit_trial_changed_lists
  COMMAND beers-test-trial-changed-lists)

# A MIP solve with output_flag=false writes nothing to std::cout, also
# in the verbose log: the PADM lanes solve their MIP blocks silenced on
# their own threads, and two of them writing the [root-timing] block at
# once would corrupt the heap.  Control: output_flag=true prints
# the block.
beers_test_executable(beers-test-silent-mip-stdout TestSilentMipStdout.cpp
  THREADS)
beers_test(NAME beers_unit_silent_mip_stdout
  COMMAND beers-test-silent-mip-stdout
  TIMEOUT 120)

# General-trigger restarts under mip-lp after SD delivery exercise the
# postsolve row map when rebuilding an incumbent. The optimum was verified
# with restarts off.  Require restart #2 so a solve with only one restart
# cannot pass.  miblp_20_20_50_0110_15_5 restarts four times under the
# default configuration, with the standard solver's root vertex as with the
# cold route's (bilevel_node_lp_cold_solves).  (miblp_20_15_50_0110_10_10
# restarts twice from the standard solver's root and not at all
# from the cold route's, for every seed: the cold route's tree does not
# depend on the seed there.)  -274.985580 is the -r mip-lp optimum (the
# -r lp-lp optimum is -285.819983).
beers_instance_test(beers_miblp_20_20_50_0110_15_5_miplp_restarts
  "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --require "^.pair-restart. #2 ")

# Restart presolve reduces the appended SD rows with the rest of the model
# (K5050W12.KNP: the first restart at node ~1300 cuts the matrix from 754
# to 695 nonzeros). Require SD delivery (the aggregated row and corner
# rows), a restart and a feasible reported incumbent.
# (K5050W12.KNP gets an aggregated row; an instance with a single
# overestimator type per link has none, its corner being the exact
# projection.)
# The tests of the pair tree under -r mip-lp below run with
# bilevel_sd_exact_row=off: on these instances every linking leader column
# is declared binary and every linked follower dual is bounded, so the
# default adds the exact strong-duality rows.  The tree then closes at or
# near the root, before the mechanism under test is reached.
beers_instance_test(beers_K5050W12.KNP_miplp_sd_restart
  "benchmark-interdiction/K5050W12.KNP" 10
  --relaxation mip-lp --threads 1
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  --require "^  SD root block .*aggregated row derived.*[1-9] corner rows? appended"
  --require "^.pair-restart. #1 "
  --require "^  Solution status +feasible")
# The bilevel heuristics under -r mip-lp (heuristics.md,
# "mip-lp heuristics"): they run whether or not the leader has integer
# columns.  h80x6320d has a continuous leader (the mip-lp model is the
# lp-lp model); the cases below it each prove one engine's incumbent on
# a leader with integer columns, under -V, whose line names the count.
# Every line it requires comes from the root; the run goes on to a node
# limit of 170 (about 3 s), so the driver's bound checks cover a tree
# beyond the root.  -t 300 only guards against a hang.
beers_instance_test(beers_h80x6320d_0_100_miplp_heuristics_on
  "benchmark-mixed-integer/h80x6320d_0_100" 300
  --relaxation mip-lp --threads 1 --solver-arg=-V
  NODE_LIMIT 170
  --require "^  Relaxation +mip-lp$"
  --require "^[[]heuristics[]] enabled under mip-lp: 0 integer leader columns$"
  --require "^  Heuristics +objective"
  --require "^ +[*]? +Completion +[0-9]")
# The completion: on T1-6-2 (50 integer leader columns) its point from
# the root LP leader, rounded, is the optimum and the injected one.
beers_instance_test(beers_T1-6-2_miplp_heuristic_completion
  "benchmark-pure-integer/T1-6-2" 30
  --relaxation mip-lp --threads 1 --solver-arg=-V
  --require-optimal
  --require "^[[]heuristics[]] enabled under mip-lp: 50 integer leader columns$"
  --require "^ +[*] +Completion +-134[.]666")
# PADM: on K5050W12.KNP (50 integer leader columns) its first block is a
# MIP, and its point is the optimum 4 562 and the injected one.
beers_instance_test(beers_K5050W12.KNP_miplp_heuristic_padm
  "benchmark-interdiction/K5050W12.KNP" 30
  --relaxation mip-lp --threads 1 --solver-arg=-V
  --require-optimal
  --require "^[[]heuristics[]] enabled under mip-lp: 50 integer leader columns$"
  --require "^ +[*] +PADM +4562 ")
# The stock heuristics of a pair model with integer columns: on
# miblp_20_20_50_0110_15_5 the ledger charges feasibility jump and RENS, and
# the completion of their points is an incumbent (its row "Completion (stock)":
# found and accepted).  With the option off, and under the literature preset,
# none of them runs; every run ends at the optimum.
beers_instance_test(beers_miblp_20_20_50_0110_15_5_miplp_stock_heuristics
  "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 60
  --relaxation mip-lp --threads 1 --solver-arg=-V
  --require-optimal
  --require "^    Completion [(]stock[)] +[1-9][0-9]* +[0-9]+ +[1-9][0-9]* +[1-9]"
  --require "^    Feasibility jump +1 .* ledger"
  --require "^    RENS +[1-9][0-9]* .* ledger")
beers_instance_test(beers_miblp_20_20_50_0110_15_5_miplp_stock_heuristics_off
  "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 60
  --relaxation mip-lp --threads 1 --solver-arg=-V
  --solver-arg=-o --solver-arg=bilevel_relaxation_heuristics=off
  --require-optimal
  --forbid "^    (Feasibility jump|RENS|Randomized rounding|Completion [(]stock[)]) ")
beers_instance_test(beers_miblp_20_20_50_0110_15_5_miplp_stock_heuristics_literature
  "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 60
  --relaxation mip-lp --threads 1 --solver-arg=-V
  --solver-arg=--preset --solver-arg=literature
  --require-optimal
  --forbid "^    (Feasibility jump|RENS|Randomized rounding|Completion [(]stock[)]) ")
# Without the completion there is nobody to take their points: on
# general20-20-20-20-20-2 the coupling gate switches it off, and none of them
# runs.
beers_instance_test(beers_general20-20-20-20-20-2_miplp_stock_heuristics_gated
  "benchmark-interdiction/general20-20-20-20-20-2" 60
  --relaxation mip-lp --threads 1 --solver-arg=-V
  --require-optimal
  --require "^[[]greedy-root[]] disabled: "
  --forbid "^    (Feasibility jump|RENS|Randomized rounding|Completion [(]stock[)]) ")
# The dual vertex search: on bmilplib_410_8 (410 integer leader columns,
# which the root-LP lane walks fixed: int_fixed=410) the lane's point is
# the injected one.  The completion and PADM are off, so the case shows
# this engine's own point (PADM's beats it with both on).
beers_instance_test(beers_bmilplib_410_8_miplp_heuristic_dvs
  "benchmark-mixed-integer/bmilplib_410_8" 60
  --relaxation mip-lp --threads 1 --solver-arg=-V
  NODE_LIMIT 1
  --solver-arg=-o --solver-arg=bilevel_greedy=off
  --solver-arg=-o --solver-arg=bilevel_padm_root=off
  --solver-arg=-o --solver-arg=bilevel_padm_node=off
  --require "^[[]heuristics[]] enabled under mip-lp: 410 integer leader columns$"
  --require "^[[]dvs-rootlp[]] .* int_fixed=410 int_row_viol=[0-9]+$"
  --require "^ +[*] +DVS [(]root LP[)] +-?[0-9]")
# The integer-column walk also runs on an exact strong-duality model
# under -r lp-lp (binarized linking columns).  The seeded walk starts
# from the completion's point (21) with its 24 binary columns fixed, finds
# its start vertex's pinned LP feasible there (start=21) and pivots on the
# follower's dual polyhedron (205 moves measured).
beers_instance_test(beers_tree-25_1-3-3_001_dvs_integer_walk
  "benchmark-network-interdiction/tree-25_1-3-3_001" 30
  --threads 1 --solver-arg=-V --require-optimal
  --require "^[[]dvs-seeded[]] src=[^ ]+ src_obj=21 start=21 .* moves=[1-9][0-9]* .* int_fixed=24 int_row_viol=0$")
# Incumbent restarts of pair models with integer columns
# (bilevel_mixed_pair_restarts, restart_policy.md).  On
# interKP-400-100-4-3 at seed 2 the second general restart's rebuild is
# unchanged (the stall flag is set), and the incumbent trigger still fires
# after it, because the incumbent's cutoff decides something: 207 of the
# 801 open pairs are resolved, 137 of them only by the
# check's probe pass, so the global domain alone (70, under a tenth) would
# not restart.  The first --require checks that order and the probe's
# share on the trigger line.  The seed is chosen for the tree: of seeds
# 0-59 none shows the order within 30 000 nodes; seed 2 shows it at node
# 70 929, while seeds 0 and 3-6 still have no trigger after their unchanged
# rebuild.  The
# control turns the option off: no trigger, and the general restarts still
# happen, so the --forbid is not vacuous.  Restarts follow node counts, so
# the lines do not depend on the machine's speed: a node limit of 75 000
# ends the run (about 30 s in a release build under a parallel ctest).
# No shorter scenario is
# known: seeds 0-39 of interKP-400-100-4-4 and interKP-400-100-5-5 and
# seeds 0-3 of 24 interKP-100, -200 and -300 models show no such
# trigger within 30 000 nodes, so both cases are in the slow tier.
# The case keeps its seed: what the probe pass resolves beyond the
# global domain depends on the global domain the tree has built when its
# incumbent arrives.  A point handed to the tree
# (TestInjectedIncumbent.cpp) is checked only at the end of the round it
# starts, and that round's propagation under its cutoff resolves the
# pairs first, so the pass resolves none of them.  The check itself does
# not depend on the seed: beers_unit_incumbent_cutoff_check drives it on a
# hand-built model; this case shows it in a tree.
beers_instance_test(beers_interKP-400-100-4-3_miplp_restart_policy
  "benchmark-interdiction/interKP-400-100-4-3" 300
  --relaxation mip-lp --threads 1
  ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  --solver-arg=--seed --solver-arg=2
  NODE_LIMIT 75000
  --require "(?s)[(]unchanged[)]$.*^.pair-restart. incumbent trigger at node [0-9]+: (?-s:.*), [0-9]+ of 801 open pairs resolved, [1-9][0-9]* of them by the probe pass under the cutoff"
  --require "^  Solution status +feasible")
beers_instance_test(beers_interKP-400-100-4-3_miplp_restart_policy_off
  "benchmark-interdiction/interKP-400-100-4-3" 300
  --relaxation mip-lp --threads 1
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  --solver-arg=--seed --solver-arg=2
  NODE_LIMIT 75000
  --solver-arg=-o --solver-arg=bilevel_mixed_pair_restarts=off
  --require "^.pair-restart. #2 "
  --forbid  "incumbent trigger")
# The LP relaxation keeps the model's free sides of pair duals and of
# non-pair continuous columns until the first restart only
# (LpRelaxation::keepModelFreeSides): a restart's presolve may rely
# on the derived bounds its model has as model bounds, so from then on
# the LP uses the domain's bounds.  The case checks, on
# interKP-400-100-4-3 at seed 0, that a restart happens (the line exists),
# that the first round kept free sides on a nonzero number of columns,
# and that no restart keeps any.  It checks the rule only: it does not
# reach the leaf closure that the rule protects (a rejected leaf point
# beyond a bound the restart's presolve relied on).  Like the other pair
# tree cases under -r mip-lp it runs with bilevel_sd_exact_row=off: with
# the exact rows the root takes about 12 s and the tree reaches a few
# hundred nodes in 20 s, far from the first restart at node 2 112.
# Restarts follow node counts: the tree restarts at nodes 2 112, 5 488
# and 10 948, and a node limit of 15 000 ends the run after the third
# (about 6 s in a release build); -t 300 only guards against a hang.
beers_instance_test(beers_interKP-400-100-4-3_miplp_restart_free_sides
  "benchmark-interdiction/interKP-400-100-4-3" 300
  --relaxation mip-lp --threads 1
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  --solver-arg=--seed --solver-arg=0
  NODE_LIMIT 15000
  --require "^[[]lp-free-sides[]] restart #1: LP columns with a free side kept: 0 [(]first round: [1-9][0-9]*[)]$"
  --forbid  "^[[]lp-free-sides[]] restart #[0-9]+: LP columns with a free side kept: [1-9]")
# The incumbent check without a restart, on an incumbent the
# test hands the tree (TestInjectedIncumbent.cpp): on
# general20-20-20-20-20-2 the second general rebuild comes back unchanged
# (the stall flag is set) at every seed, and at the first tree round
# after it the test offers a point that relaxes two leader rows
# (199 941; the candidate one-opt is off, or it would offer that point
# one row lower).  Its cutoff resolves none of the 76 open pairs and
# fixes no column, so the tree is kept: no incumbent trigger, and the
# run ends Optimal at 99 941, the -r mip-lp optimum.  The root, stock and
# node PADM heuristics are off: the tree's own incumbents then relax three
# leader rows or more (299 925 and above) when the point arrives, so the
# point reaches the check at every seed (seeds 0 to 39).  Node PADM, whose
# no-point runs measure the incumbent against the tree's dual bound, finds
# 199 907 and the optimum before that moment.
beers_test_executable(beers-test-injected-incumbent TestInjectedIncumbent.cpp
  "${PROJECT_SOURCE_DIR}/beers/app/presets.cpp"
  INCLUDE_DIRECTORIES
    "${PROJECT_SOURCE_DIR}/beers/app")
beers_test(NAME beers_general20-20-20-20-20-2_miplp_incumbent_check
  LABELS beers_instance
  COMMAND beers-test-injected-incumbent
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
    "${BEERS_CHECK_POINTS}/general20-20-20-20-20-2_two_relaxed_rows.sol"
    unchanged 0 100000 99941 --require-optimal
    -o bilevel_candidate_one_opt=off
    -o bilevel_root_heuristics=off -o mip_heuristic_effort=0
    -o bilevel_padm_node=off
    "[(]unchanged[)]$"
    "^\\[test\\] point 1 offered"
    "^\\[pair-restart\\] incumbent check at node [0-9]+: incumbent 199941, .*, 0 of 76 open pairs resolved, 0 of them by the probe pass under the cutoff.* no restart$"
    "!incumbent trigger")
# A check that keeps the tree on pairs its probe pass resolves, then the
# stale stall flag: weish11.dat-50 (vendored from BOBILib) at
# seed 7.  After an unchanged rebuild the incumbent at node 29 843
# resolves 6 of the 80 open pairs, all of them only by the check's probe
# pass, under a tenth: the tree is kept and takes the pass's column
# decisions.  With them 21 of the 202 column bounds are tighter than the
# model's, so the next incumbent restarts without a check, and the run
# ends Optimal at 595.905882353, the -r mip-lp optimum, in 226 336
# nodes (about 30 s in a release build).  The proof needs the whole
# tree, so no node limit can end the run; its node count does not
# depend on the clock, and -t 300 only guards against a hang.  The seed
# is chosen for the tree: of seeds 0-19, 7, 9, 12, 14 and 19 show the
# order, all without a restart between the two lines.
# The case keeps its seed for the reason the restart policy case above
# does: a handed point leaves the probe pass nothing to resolve; the kept
# decisions and the stale flag are also in beers_unit_incumbent_cutoff_check.
beers_instance_test(beers_weish11.dat-50_miplp_incumbent_check_probe
  "benchmark-interdiction/weish11.dat-50" 300
  --relaxation mip-lp --threads 1
  ${BEERS_MIPLP_TREE_HEUR_OFF_SA} --require-optimal
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  --solver-arg=--seed --solver-arg=7
  --require "(?s)[(]unchanged[)]$.*^.pair-restart. incumbent check at node [0-9]+: (?-s:.*), [1-9][0-9]* of [0-9]+ open pairs resolved, [1-9][0-9]* of them by the probe pass under the cutoff(?-s:.*) no restart$.*^.pair-restart. incumbent trigger at node [0-9]+: (?-s:.*), no check: [0-9]+ of [0-9]+ columns tightened since the unchanged rebuild$")
# The same check at a pause of the asynchronous tree (four threads), on
# interdiction45-3 at seed 8 (TestAsyncTreeIncumbentPause.cpp): the three
# other scheduler threads are held by the test, so worker 0 processes
# every node of the four-worker tree, and the run does not depend on
# thread timing (the test also turns the root probe's parallel pass off;
# with 45 column pairs, under the 64 the pass needs, this
# model runs the serial pass either way).  A general rebuild comes back
# unchanged, and the incumbent
# at node 17 639 resolves 3 of the 66 open pairs, by the check's probe
# pass, so the tree is kept at the pause that checks it.  An
# Optimal claim must match 558.691176471, the -r mip-lp optimum; the node
# limit ends the run after the first checks.  The scenario depends on the
# tree, so on the seed and on any change that moves the tree: within the
# 100 000 nodes, seeds 0-2 and 4-11 reach it (first such check between
# nodes 8 221 and 74 249; at seeds 1, 4, 6, 8 and 11 the probe pass
# resolves pairs), seed 3 does not.  When the case fails at "an incumbent
# check at a pause kept the tree after it", try the other seeds before
# suspecting the check.
beers_test_executable(beers-test-async-tree-incumbent-pause
  TestAsyncTreeIncumbentPause.cpp)
beers_test(NAME beers_interdiction45-3_miplp_j4_incumbent_check
  LABELS beers_instance
  COMMAND beers-test-async-tree-incumbent-pause check
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/interdiction45-3"
    8 100000 558.691176471
  PROCESSORS 4)
# The incumbent trigger on a mip-lp run that solves
# (TestInjectedIncumbent.cpp): K5050W12.KNP gets a point of objective
# 6 471 before the root and the optimum 4 562 at the first tree round,
# which closes far more than a quarter of the tree-start gap; the trigger
# restarts the tree, and the run ends Optimal at 4 562, the -r mip-lp
# optimum.  The root and stock heuristics are off, so the tree
# still holds the first point when the second arrives (seeds 0 to 39).
beers_test(NAME beers_K5050W12.KNP_miplp_incumbent_restart
  LABELS beers_instance
  COMMAND beers-test-injected-incumbent
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/K5050W12.KNP"
    "${BEERS_CHECK_POINTS}/K5050W12.KNP_6471.sol,${BEERS_CHECK_POINTS}/K5050W12.KNP_optimum.sol"
    setup,tree 1 60000 4562 --require-optimal
    -o bilevel_root_heuristics=off -o mip_heuristic_effort=0
    -o bilevel_sd_exact_row=off
    "^\\[test\\] point 1 offered after setup"
    "^\\[test\\] point 2 offered at the top of a tree round, incumbent 6471$"
    "^\\[pair-restart\\] incumbent trigger at node [0-9]+: 6471 -> 4562 ")
# A user point of another width is declined, not read: weish13.dat-50 gets
# the exact strong-duality rows of its declared-binary leader, so its KKT
# model has product columns that the stored point (written for the pair
# model) lacks.
beers_test(NAME beers_weish13.dat-50_miplp_user_point_other_width
  LABELS beers_instance
  COMMAND beers-test-injected-incumbent
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/weish13.dat-50"
    "${BEERS_CHECK_POINTS}/weish13.dat-50_optimum.sol"
    setup 0 1 759.423076923 --other-width
    "^\\[test\\] point 1 offered after setup"
    "User solution has [0-9]+ entries, the model has [0-9]+ columns: ignored$")
# The candidate one-opt (setupCandidateOneOpt, heuristics.md):
# general20-20-20-20-20-2 relaxes leader rows at objective cost 1e5 each.
# At the first tree round the test offers a point that relaxes a row it
# does not need (199 941, TestInjectedIncumbent.cpp); the one-opt offers
# it one unit lower, at the optimum 99 941, whatever incumbent the seed's
# tree holds (seeds 0 to 39).  The -V line of the move is the check.  Its
# controls: with bilevel_candidate_one_opt off, and under the literature
# preset (which sets it off), the same point is taken as given and no
# point moves.  TestMechanismModels.cpp checks the move on a constructed
# model.
beers_test(NAME beers_general20-20-20-20-20-2_miplp_candidate_one_opt
  LABELS beers_instance
  COMMAND beers-test-injected-incumbent
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
    "${BEERS_CHECK_POINTS}/general20-20-20-20-20-2_two_relaxed_rows.sol"
    tree 0 100000 99941 --require-optimal ${BEERS_MIPLP_TREE_HEUR_OFF_O}
    "^\\[test\\] point 1 offered"
    "^\\[one-opt\\] objective 199941 -> 99941 at node ")
foreach(_ctl off literature)
  if(_ctl STREQUAL "off")
    set(_ctl_args -o bilevel_candidate_one_opt=off)
  else()
    set(_ctl_args --preset literature)
  endif()
  beers_test(NAME beers_general20-20-20-20-20-2_miplp_candidate_one_opt_${_ctl}
    LABELS beers_instance
    COMMAND beers-test-injected-incumbent
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
      "${BEERS_CHECK_POINTS}/general20-20-20-20-20-2_two_relaxed_rows.sol"
      tree 0 20000 99941 ${_ctl_args}
      "^\\[test\\] point 1 offered"
      "!one-opt")
endforeach()

# The same trigger restarts the asynchronous tree at four threads:
# decided at each pause on the synced incumbent.  On
# interKP-400-100-5-5 at seed 0 (TestAsyncTreeIncumbentPause.cpp, the
# setting of the check above: four threads, the three other scheduler
# threads held, worker 0 processes every node of the four-worker tree,
# and the root probe's parallel pass, whose own threads are not held, is
# off, so the run does not depend on thread timing) the asynchronous
# tree is armed at node 1 735, and at node 2 565 worker 0 has found
# 7 683 against the tree-start incumbent 10 672, 58.8 % of the tree-start
# gap.  The pause that syncs it fires the trigger and ends the
# asynchronous tree in a restart (-V: [async-tree] ... restart).  A
# trigger in the single-worker pre-phase restarts before the fan-out and
# has no such report: seed 17 fires only there (at node 1 878, after one
# general restart), and the test fails on it, a live control.  The run
# ends Optimal at 5593, the -r mip-lp optimum.
beers_test(NAME beers_interKP-400-100-5-5_miplp_j4_incumbent_restart
  LABELS beers_instance
  COMMAND beers-test-async-tree-incumbent-pause trigger
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/interKP-400-100-5-5"
    0 100000 5593
  PROCESSORS 4)

# The automatic branching-point rule (branching_policies.md, section 7)
# decides once, on the root LP before the root separation loop; it needs a
# model without integer columns, boxed pair duals and an incumbent there
# before it may choose the face point, and decides those before the face
# LP (canonical point -1).  OR10x500-0.50_6.dat-0 has boxed duals and at
# least two coupled follower rows.  Under -r lp-lp it has no integer
# column; the root heuristics find an incumbent (Polish, on each of the
# seeds 0 to 9) and the rule turns on (140 violated pairs at the canonical
# point, at least 30 needed).  With the bilevel heuristics
# off it has no incumbent at the root, so the incumbent condition alone
# keeps the rule off.  general20-20-10-20-20-4 (generalized interdiction)
# has no integer column under -r lp-lp, an incumbent, no free column and 19
# coupled follower rows, but 20 pair duals without a finite bound: the
# bounded-dual condition alone keeps the rule off.  The no-incumbent and
# unbounded-duals runs stop on a node limit (exit code 8); the incumbent
# run ends by its proof of optimality (exit code 0).  The time limit of
# 300 s only guards against a hang.
beers_instance_test(beers_branching_point_auto_no_incumbent
  "benchmark-interdiction/OR10x500-0.50_6.dat-0" 300
  --threads 1 --solver-arg=-V
  NODE_LIMIT 500
  ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
  --expect-exit 8
  --require "Face-canonical branching [(]auto[)]: off [(]integer columns 0, root LP optimal, .*free columns 0, coupled follower rows [1-9][0-9]*, unbounded pair duals 0, incumbent no, violated pairs at the root LP [0-9]+, at its canonical point -1[)]"
  --forbid  "Face-canonical branching [(]auto[)]: on")
beers_instance_test(beers_branching_point_auto_incumbent
  "benchmark-interdiction/OR10x500-0.50_6.dat-0" 300
  --threads 1 --solver-arg=-V
  --expect-exit 0
  --require "Face-canonical branching [(]auto[)]: on [(]integer columns 0, .*unbounded pair duals 0, incumbent yes, violated pairs at the root LP [0-9]+, at its canonical point [0-9]+[)]")
beers_instance_test(beers_branching_point_auto_unbounded_duals
  "benchmark-interdiction/general20-20-10-20-20-4" 300
  --threads 1 --solver-arg=-V
  NODE_LIMIT 50
  --expect-exit 8
  --require "Face-canonical branching [(]auto[)]: off [(]integer columns 0, root LP optimal, .*free columns 0, coupled follower rows [1-9][0-9]*, unbounded pair duals [1-9][0-9]*, incumbent yes, violated pairs at the root LP [0-9]+, at its canonical point -1[)]"
  --forbid  "Face-canonical branching [(]auto[)]: on")

# The integer condition: on a model with integer columns the rule keeps
# the node point, and the root keeps its complementarity cuts.
# OR10x500-0.50_6.dat-0 under -r mip-lp keeps its 500 binary leader
# columns; with the exact strong-duality rows off (they satisfy the pairs
# the root cuts would cut) every other condition holds (an incumbent from
# the root heuristics, boxed duals, 125 violated pairs at the root LP), the
# rule stays off before the face LP, and the root separates 34 cuts.  The
# matched control under -r lp-lp with the same options
# (beers_branching_point_face_no_root_cuts; the exact rows are not built
# there) has no integer column, chooses the face point and separates none.
beers_instance_test(beers_branching_point_auto_integer_columns
  "benchmark-interdiction/OR10x500-0.50_6.dat-0" 300
  --relaxation mip-lp --threads 1 --solver-arg=-V
  NODE_LIMIT 20
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  --expect-exit 8
  --require "Face-canonical branching [(]auto[)]: off [(]integer columns [1-9][0-9]*, root LP optimal, .*free columns 0, coupled follower rows [1-9][0-9]*, unbounded pair duals 0, incumbent yes, violated pairs at the root LP [0-9]+, at its canonical point -1[)]$"
  --require "^ +[1-9][0-9]* Complementarity [(]"
  --forbid  "Face-canonical branching [(]auto[)]: on")

# The face point takes the root's complementarity cuts off
# (branching_policies.md section 7).  OR10x500-0.50_6.dat-0 under -r lp-lp:
# the rule decides for the face point before the root separation loop (the
# decision line precedes the Separation row) and the whole run, with node
# cuts off by default, separates no complementarity cut.  The matched
# control with the node point and the same options separates 32 or 33 root cuts in five rounds
# (seeds 0 to 9) and takes no decision.  Both stop on the node limit.
beers_instance_test(beers_branching_point_face_no_root_cuts
  "benchmark-interdiction/OR10x500-0.50_6.dat-0" 300
  --threads 1 --solver-arg=-V
  NODE_LIMIT 20
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  --expect-exit 8
  --require "Face-canonical branching [(]auto[)]: on [(]integer columns 0, [^)]*violated pairs at the root LP [0-9]+, at its canonical point [0-9]+[)], no root complementarity cuts$(?s:.*)^  Separation "
  --require "^ +0 Complementarity [(]")
beers_instance_test(beers_branching_point_node_root_cuts
  "benchmark-interdiction/OR10x500-0.50_6.dat-0" 300
  --threads 1 --solver-arg=-V
  NODE_LIMIT 20
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  --solver-arg=-o --solver-arg=bilevel_complementarity_branching_point=node
  --expect-exit 8
  --require "^ +[1-9][0-9]* Complementarity [(]"
  --forbid  "Face-canonical branching")

# The node queue's self-check on a 1,400-node tree: every queued stack
# against the domain's reduction, every pop against the stack queued, and
# the per-column index against the open nodes' stacks (it aborts with an
# "BEERS_NODE_STACK_CHECK:" message on a mismatch).
beers_instance_test(beers_node_queue_self_check
  "benchmark-interdiction/OR10x100-0.50_10.dat-50" 60
  --threads 1
  --expect-exit 0
  --require "Status +Optimal"
  --forbid  "BEERS_NODE_STACK_CHECK:"
  ENVIRONMENT "BEERS_NODE_STACK_CHECK=1")
# The same check on the asynchronous tree's public queues, which take the
# live queues' nodes with their path tree (NodeQueue::absorb): a
# -j 2 tree with a frontier of about 2,000 nodes at the node limit.
beers_instance_test(beers_node_queue_self_check_async
  "benchmark-interdiction/OR10x500-0.50_6.dat-0" 120
  --relaxation mip-lp --threads 2
  NODE_LIMIT 5000
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  --expect-exit 8
  --require "Status +Solution limit reached"
  --forbid  "BEERS_NODE_STACK_CHECK:"
  ENVIRONMENT "BEERS_NODE_STACK_CHECK=1")
# The node profile (BEERS_NODE_PROFILE) is gathered when the tree runs at
# one thread (MipCounters::node_profile_): -j 1 prints the [node-profile]
# report; -j 4 runs the asynchronous tree and prints one line instead.
beers_instance_test(beers_node_profile_j1
  "benchmark-interdiction/general20-20-10-20-20-4" 60
  --threads 1
  --require "^[[]node-profile[]] nodes=[1-9]"
  --forbid  "^Node profile: not reported"
  ENVIRONMENT "BEERS_NODE_PROFILE=1")
beers_instance_test(beers_node_profile_j4
  "benchmark-interdiction/general20-20-10-20-20-4" 60
  --threads 4
  --require "^Node profile: not reported, it is gathered at one thread only$"
  --forbid  "[[]node-profile[]]"
  ENVIRONMENT "BEERS_NODE_PROFILE=1")
# At -j 4 with the serial tree the profile is gathered and reported.
beers_instance_test(beers_node_profile_j4_serial_tree
  "benchmark-interdiction/general20-20-10-20-20-4" 60
  --threads 4
  --solver-arg=--serial-tree
  --require "^[[]node-profile[]] nodes=[1-9]"
  --forbid  "^Node profile: not reported"
  ENVIRONMENT "BEERS_NODE_PROFILE=1")

# Auxiliary solves at -j >= 2 (beers/lp_iface/AuxiliarySolve.h).  Every case
# above runs at -j 1, where a private Highs with threads=1 matches the
# scheduler; at -j >= 2 run() refuses it, and the SD probe (so the EF row)
# and every lambda-cleanup LP ran dead -- no objective changes, only the
# work, which is why a reference-optimum check never saw it.  At -j 2 this
# instance must still derive the EF row and run lambda-cleanup without a
# single errored solve.  The --require patterns keep the check from
# passing vacuously if either feature stops running here for any reason.
# (OR10x100-0.50_10.dat-50 derives an EF row; an instance with a single
# overestimator type per link solves no EF.)
beers_instance_test(beers_OR10x100-0.50_10.dat-50_j2
  "benchmark-interdiction/OR10x100-0.50_10.dat-50" 30
  --threads 2
  --require "SD root block +.*EF: aggregated row derived"
  --require "[[]lambda-cleanup[]] calls=[1-9]"
  --forbid  "SD root block +.*first LP solve failed"
  --forbid  "error=[1-9]"
  ENVIRONMENT "BEERS_LAMBDA_CLEANUP_STATS=1;BEERS_DETERMINISTIC=0")
# The node-LP engine end to end on the parallel tree (-j 3, wall mode):
# tree workers each solve their node LPs on their own engine.  The run
# must reach the reference optimum and at least one backend must report
# engine answers (BEERS_LP_NODE_SPARSE ... status=opt:k with k > 0).
beers_instance_test(beers_general20-20-20-20-20-2_j3_engine
  "benchmark-interdiction/general20-20-20-20-20-2" 60
  --threads 3
  --require "^BEERS_LP_NODE_SPARSE loads=.* status=opt:[1-9]"
  --forbid  "error=[1-9]"
  ENVIRONMENT "BEERS_DETERMINISTIC=0;BEERS_LP_NODE_LP_REPORT=1")
# The tree a -j 2 run gets: the asynchronous tree on a model with pairs
# and integer columns and on a pure-pair model, the serial
# tree with --serial-tree.  Worker 1's busy time in the [worker-profile]
# line proves that the tree really fanned out.
beers_test(NAME beers_parallel_tree_rule
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_parallel_tree_rule.py"
                   "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
  PROCESSORS 2)

# Tree restarts in the asynchronous tree
# (parallel_tree_search.md, "The asynchronous loop", its paragraph on tree
# restarts):
# the general huge-tree vote restarts a fanned-out tree, with a
# restarts-off control.
beers_test(NAME beers_async_tree_restart_stock
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_async_tree_restart.py"
                   stock "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
  PROCESSORS 2)

# The asynchronous tree's worker queues in the tree memory accounting:
# at -j 2 the report's "Open nodes" line shows the frontier
# the queues hold at a node limit, and bilevel_max_tree_memory counts them
# (the -j 1 run is the control of the memory stop).
beers_test(NAME beers_async_tree_memory
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_async_tree_memory.py"
                   "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
  TIMEOUT 600 PROCESSORS 2)

# The free-memory floor (bilevel_min_free_memory) stops the tree with the
# memory status and one floor warning: floor_hold (LD_PRELOAD) makes the
# memory probe's resident-set reading show 1000 MB (under the floor's 1 GB
# gate) and then 1200 MB a few seconds into the tree, without allocating
# anything, and the serial tree's limit check (-j 1) or the asynchronous
# tree's workers (-j 2, after the tree went parallel) see it
# (check_free_memory_floor.py says what each case asserts).  The memory
# probe reads /proc, and floor_hold interposes glibc functions: Linux only.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  add_library(beers_floor_hold MODULE floor_hold.cpp)
  target_link_libraries(beers_floor_hold PRIVATE Threads::Threads ${CMAKE_DL_LIBS})
  foreach(_threads 1 2)
    beers_test(NAME beers_free_memory_floor_j${_threads}
               COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_free_memory_floor.py"
                       "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
                       "$<TARGET_FILE:beers_floor_hold>" ${_threads}
      TIMEOUT 600 PROCESSORS ${_threads})
  endforeach()
endif()


# The heuristic hook's node call point under the parallel tree
# (parallel_tree_search.md, "The asynchronous loop", its paragraph on
# the node-heuristic hook): with more than one worker the workers defer
# their cadence points and the main thread replays them at the
# asynchronous loop's pauses and at the barrier loop's round tops.  Each
# mode has a -j 1 control (node calls, nothing deferred).
# Neither mode depends on wall time: both end on a node limit, and
# BEERS_TICKS_PER_SEC=1e6 makes the async run's pauses come from the
# incumbents its workers find (the 5 s wall heartbeat only
# adds pauses on a slow machine).  So the async case need not run
# alone: a loaded machine slows it down but cannot fail it.  PROCESSORS 2
# tells ctest -j that its -j 2 run keeps two threads busy; it schedules,
# it does not reserve CPUs against other processes.
# The barrier loop runs a model whose PRESOLVED form has no pairs:
# synth_barrier_mkp under -r mip-lp, a binary leader over a follower the
# bilevel presolve resolves; such a leader gets the node heuristics,
# so the hook is installed (parallel_tree_search.md, "The
# asynchronous loop").
foreach(_mode IN ITEMS async barrier)
  beers_test(NAME "beers_node_hook_parallel_${_mode}"
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_hook_parallel.py"
            ${_mode} "$<TARGET_FILE:beers>"
            "${BEERS_INSTANCE_ROOT}"
    PROCESSORS 2)
endforeach()

# The three feature controls that have no former variable, each switched
# off, must keep the reference optimum: the complementarity tightening in
# presolve (the pair release still runs), the parallel root probe and the
# cut-usefulness detector (with node cuts, where it acts).  The probe fans
# out only for an LP-backed pass over at least 64 column pairs and more
# than one thread; bmilplib_410_8 at -j 2 in wall mode has 200, so the
# default arm must print the side worker's slice (BEERS_PROBE_TRACE) and
# the off arm must not.
beers_instance_test(beers_general20-20-10-20-20-4_compl_tightening_off
  "benchmark-interdiction/general20-20-10-20-20-4" 60
  --solver-arg=-o --solver-arg=bilevel_presolve_compl_tightening=off)
beers_instance_test(beers_bmilplib_410_8_j2_parallel_probe
  "benchmark-mixed-integer/bmilplib_410_8" 30
  --threads 2
  --require "^[[]probe-par[]] slice 1: [1-9]"
  ENVIRONMENT "BEERS_DETERMINISTIC=0;BEERS_PROBE_TRACE=1")
beers_instance_test(beers_bmilplib_410_8_j2_parallel_probe_off
  "benchmark-mixed-integer/bmilplib_410_8" 30
  --threads 2
  --require "^[[]probe[]] pass done"
  --forbid  "[[]probe-par[]]"
  --solver-arg=-o --solver-arg=bilevel_parallel_root_probe=off
  ENVIRONMENT "BEERS_DETERMINISTIC=0;BEERS_PROBE_TRACE=1")
# The parallel pass's side workers must not touch shared MIP state
# (compl_probe.md, "Side workers never touch shared MIP state"): every
# access on a side thread (clique extraction, global-domain bound change,
# addIncumbent, trySolution, the shared profiler) is counted, and the
# pass's BEERS_PROBE_TRACE line prints the count, which must be 0 on every
# pass.  Each arm also requires the path that could touch it:
# -r lp-lp: the side workers' proofs (2-7 per pass at -j 4: dual proofs
#   keep tiny terms on unbounded columns and refuse those proofs,
#   HiGHS #3223; the pre-sniff copies on the side threads would run the
#   shared profiler);
# -r mip-lp: the incumbent candidates of the side workers' pre-sniff
#   copies, buffered for the main thread (180 at the first root on
#   every run), and the pass after the restart at node 723 (serial tree,
#   node limit), where side workers' proofs that extract cliques into the
#   shared table would corrupt the heap on eilB101_0_100.
# The race itself needs a sanitizer; the count is the Release-visible guard.
# The mip-lp arm runs in wall mode and ends on its node limit (48 to 76 s
# on four idle CPUs); -t 600 only guards against a hang.
beers_instance_test(beers_bmilplib_410_8_lplp_j4_probe_side_threads
  "benchmark-mixed-integer/bmilplib_410_8" 30
  --threads 4
  --require "^[[]probe-par[]] 4 workers, [0-9]+ decisions merged, [1-9][0-9]* side-worker proofs, 0 side-thread shared accesses"
  --forbid  ", [1-9][0-9]* side-thread shared accesses"
  --forbid  "shared state touched on a side thread"
  ENVIRONMENT "BEERS_DETERMINISTIC=0;BEERS_PROBE_TRACE=1")
beers_instance_test(beers_bmilplib_410_8_miplp_j4_probe_side_threads
  "benchmark-mixed-integer/bmilplib_410_8" 600
  --relaxation mip-lp --threads 4
  --require "^.pair-restart. #1 "
  --require "^[[]probe-par[]] 4 workers, [0-9]+ decisions merged, [0-9]+ side-worker proofs, 0 side-thread shared accesses, ([2-9][0-9]|[1-9][0-9][0-9]+) deferred solutions$"
  --forbid  ", [1-9][0-9]* side-thread shared accesses"
  --forbid  "shared state touched on a side thread"
  --solver-arg=--serial-tree
  NODE_LIMIT 1000
  ENVIRONMENT "BEERS_DETERMINISTIC=0;BEERS_PROBE_TRACE=1")
# The lp-lp arm's guard on a hand-built model (TestParallelProbeSideWorkers.cpp,
# RootProbe run directly at four threads, seeds 0 to 39): every third of
# its 96 pairs is refutable by the probe LP only, so every side worker's
# slice holds refutable pairs and the side workers must build at least one
# proof per such pair, with no shared access on a side thread.  The proof
# count of the lp-lp arm above depends on the run.
beers_test_executable(beers-test-parallel-probe-side-workers
  TestParallelProbeSideWorkers.cpp
  INCLUDE_DIRECTORIES
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
beers_test(NAME beers_unit_parallel_probe_side_workers
  COMMAND beers-test-parallel-probe-side-workers PROCESSORS 4)
beers_instance_test(beers_general20-20-10-20-20-4_cut_use_detector_off
  "benchmark-interdiction/general20-20-10-20-20-4" 60
  --solver-arg=-C --solver-arg=both
  --solver-arg=-o --solver-arg=bilevel_cut_use_detector=off)

# ComplementarityBranchingPolicy (beers/bnb/ComplementarityBranching.h):
# registry + option resolution, the built-in rules on controlled candidate
# lists (tie-breaking, tiny products, pseudocost fallback, lambda-cleanup
# re-rank, leverage promotion), and end-to-end solves of small pair models
# with policies registered BY NAME through the public API -- an example
# rule, a recording rule asserting the engine's candidate contract (row
# pairs, upper-side pairs, the pin flip), and abstaining / out-of-range
# rules the engine's safety net must absorb.  Catch2, like third_party/highs/check/'s suite.
beers_test_executable(beers-test-compl-branching
  TestComplementarityBranching.cpp
  INCLUDE_DIRECTORIES
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
beers_test(NAME beers_unit_compl_branching COMMAND beers-test-compl-branching)
# The face LP of the branching-point strategy stopped before any simplex
# work (iteration limit 0 through its LP service) falls back to the node
# point.
beers_test(NAME beers_face_iteration_fallback
  COMMAND beers-test-compl-branching "[.face_iteration_fallback]"
  TIMEOUT 120)
# Engine-side leverage promotion: needs the per-process latched
# BEERS_BRANCH_LEVERAGE_FRAC gate at 0, hence its own process.  A dropped
# promoted-pair guard shows up as an endless no-op dive, hence the timeout.
beers_test(NAME beers_unit_compl_branching_promotion
  COMMAND beers-test-compl-branching "[.compl_branching_promotion]"
  ENVIRONMENT "BEERS_BRANCH_LEVERAGE_FRAC=0" TIMEOUT 120)

# Search mechanisms on small constructed pair models
# (TestMechanismModels.cpp): the model puts the solver into the state the
# mechanism reacts to before any search, so the cases do not depend on a
# seed's tree; each runs seeds 0 to 39.  The singleton complementarity
# equation case guards the d != 0 skip in rowPresolve (a build without
# that skip stops on SIGFPE at seed 0); its benchmark run
# reached the guard only after a pair restart, at 1 of seeds 0 to 39.
beers_test_executable(beers-test-mechanism-models TestMechanismModels.cpp
  INCLUDE_DIRECTORIES
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
beers_test(NAME beers_unit_mechanism_models COMMAND beers-test-mechanism-models)

# The node-relaxation seam (beers/node): a test-only relaxation that offers
# less than the default, through every search rule the default never
# reaches.  Each case solves in child processes of the binary.
beers_test_executable(beers-test-node-cut-dual-mask TestNodeCutDualMask.cpp)
beers_test(NAME beers_node_cut_dual_mask COMMAND beers-test-node-cut-dual-mask)
# Tree nodes without an LP verdict, through a test-only node relaxation:
# a node with an open pair is branched, never closed; a node with every
# pair fixed whose re-solves fail keeps its bound (the tree ends Unknown).
beers_test_executable(beers-test-unresolved-node TestUnresolvedNode.cpp)
foreach(_case branch leaf)
  beers_test(NAME beers_unresolved_node_${_case}
    COMMAND beers-test-unresolved-node ${_case})
endforeach()
beers_test_executable(beers-test-node-relaxation-seam
  TestNodeRelaxationSeam.cpp)
# The leaves case (the last instance) needs accepted unattained leaves
# with an unfixed integer column under the handicapped relaxation:
# hp1.dat-100 mip-lp with the standard root has them (10 leaves, 15
# recoveries); T1-6-2 had them only with the HiGHS simplex in its
# solver objects.
foreach(_case transparency correctness parallel restart)
  beers_test(NAME beers_node_relaxation_seam_${_case}
    LABELS beers_instance
    COMMAND beers-test-node-relaxation-seam ${_case}
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
      "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
      standard-root
    TIMEOUT 900)
endforeach()
# One upper limit per evaluation at four threads needs a tree
# that always fans out, also on a loaded runner, and a limit published by
# another worker during an evaluation.  On hp1.dat-100 (the parallel
# case's instance) the mask-0 tree is 118-128 nodes at some seeds and
# stayed on one worker in 5 of 30 runs under load;
# miblp_20_20_50_0110_15_5 (-r mip-lp, about 4 s of tree at -j 1, about
# 100,000 nodes) fanned out in 30 of 30 seeds under load and published
# during an evaluation in every one.  It is the <parallel> argument; the
# case reads no other instance.
beers_test(NAME beers_node_relaxation_seam_limit_snapshot
  LABELS beers_instance
  COMMAND beers-test-node-relaxation-seam limit_snapshot
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
    "${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_20_50_0110_15_5"
    "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
    standard-root
  TIMEOUT 900 PROCESSORS 4)
# The restart case at two threads: the asynchronous tree
# restarts through the seam on K5050W12.KNP (-r mip-lp), with a
# restarts-off control.
beers_test(NAME beers_node_relaxation_seam_restart_parallel
  LABELS beers_instance
  COMMAND beers-test-node-relaxation-seam restart_parallel
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
    "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/K5050W12.KNP"
  TIMEOUT 150 PROCESSORS 2)

# A search limit is a limit: mip_max_nodes and
# mip_max_improving_sols end the solve with "Solution limit reached",
# exit code 8 and both bounds around the optimum, through the Solver API
# and the command line, not as "Numerical trouble", exit 4, without
# bounds.  objective_target ends it with "Objective target reached", exit
# code 9 and both bounds, under lp-lp and mip-lp.
beers_test_executable(beers-test-search-limits TestSearchLimits.cpp)
beers_test(NAME beers_search_limits
  COMMAND beers-test-search-limits $<TARGET_FILE:beers>
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
    -201.513514 -150
  TIMEOUT 300)
beers_test(NAME beers_search_limits_miplp
  COMMAND beers-test-search-limits $<TARGET_FILE:beers>
    "${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_15_50_0110_10_10"
    -165.947368 -100 mip-lp
  TIMEOUT 300)

# An unbounded relaxation is not a verdict on the bilevel problem:
# "Unbounded relaxation", exit code 10, dual bound -inf and a
# Reason row, for a bilevel problem that is unbounded, one with a finite
# optimum and one that is infeasible, each behind an unbounded relaxation.
# main reported the presolve and root-LP "infeasible or unbounded" verdict
# as "Infeasible".  A model that solves as a plain LP (lower level resolved
# by presolve) is the whole problem: its ray gives "Unbounded", exit 11;
# with an integer column under mip-lp it stays exit 10.  Controls: a relaxation that is infeasible behind a
# dual-infeasible column, and a plainly infeasible model, still exit 2.
beers_test_executable(beers-test-unbounded-relaxation
  TestUnboundedRelaxation.cpp)
beers_test(NAME beers_unbounded_relaxation
  COMMAND beers-test-unbounded-relaxation $<TARGET_FILE:beers>
    "${BEERS_INSTANCE_ROOT}/synthetic"
  TIMEOUT 300)

# The asynchronous tree ends when a spawned worker task never starts:
# the other scheduler thread is held by a task of its own for
# the whole -j 2 solve of hp1.dat-100 (mip-lp), so worker 1 cannot enter
# the loop; the solve must still end Optimal instead of polling until its
# time limit.
beers_test_executable(beers-test-async-tree-unstarted-worker
  TestAsyncTreeUnstartedWorker.cpp)
beers_test(NAME beers_async_tree_unstarted_worker
  LABELS beers_instance
  COMMAND beers-test-async-tree-unstarted-worker
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100" mip-lp 1536
  TIMEOUT 420 PROCESSORS 2)

# Original-space check consistency: solutionFeasible and
# verifyComplementarityInOriginalSpace judge a trento1-type row (b = 1e10,
# activity 0, 1 and 2 ulps from b) on the same activities, and the row-bound
# and row-/column-pair tests round alike (TestComplCheckConsistency.cpp).
beers_test_executable(beers-test-compl-check-consistency
  TestComplCheckConsistency.cpp)
beers_test(NAME beers_unit_compl_check_consistency
           COMMAND beers-test-compl-check-consistency)

# ThreadSanitizer smoke run, only in a DEBUG_MEMORY=Thread
# build: the root LP race, the PADM lanes and the asynchronous tree with
# its restarts on K5050W12.KNP (mip-lp, -j 4).  Any report fails the test:
# the run halts at the first one, before the status line the test
# requires; beers/check/tsan.supp holds the toolchain false positives.
# The tree at -j 4 is not deterministic and has a long tail under the
# sanitizer (31,000 to 37,000 nodes took 312 to 381 s), so a node limit
# ends the run; the races are checked while it runs, the optimum is not
# needed.  See docs/parallel_tree_search.md, "Checking for data races".
# check_tsan_smoke.py judges the run: exit code 0 or 8 (node
# limit), the status line, and no ThreadSanitizer in stdout or stderr.
# A PASS_REGULAR_EXPRESSION would make CTest ignore the exit code, so a
# run that printed the status line and then crashed would pass.  The
# judge's self-test (stand-in commands with canned logs, no solver run)
# runs in every build.
set(BEERS_TSAN_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/check_tsan_smoke.py")
beers_test(NAME beers_tsan_smoke_selftest
           COMMAND ${Python3_EXECUTABLE} "${BEERS_TSAN_SCRIPT}" selftest)
if(DEBUG_MEMORY STREQUAL "Thread")
  beers_test(NAME beers_tsan_smoke
    COMMAND ${Python3_EXECUTABLE} "${BEERS_TSAN_SCRIPT}" run
      "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
    ENVIRONMENT "TSAN_OPTIONS=suppressions=${CMAKE_CURRENT_SOURCE_DIR}/tsan.supp:halt_on_error=1:exitcode=66:history_size=7"
    TIMEOUT 600 PROCESSORS 4)
endif()

# A stock heuristic's point that violates a pair goes to the completion and
# is no incumbent (TestRelaxationPoints.cpp), on a pair model with binary
# columns at seeds 0 to 19.
beers_test_executable(beers-test-relaxation-points TestRelaxationPoints.cpp
  INCLUDE_DIRECTORIES
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
beers_test(NAME beers_unit_relaxation_points
  COMMAND beers-test-relaxation-points)

# The same points on a root set up by hand (TestRootRelaxationPoints.cpp):
# RENS on a root LP with cut rows frees exactly the rows with a dual entry; a
# point enters only during a stock heuristic call, and there is none without
# the completion; a point of another column space is not published, and a
# restart drops the point; feasibility jump stops at the cap of the call and
# at the time limit, also in a sub-MIP; the cap also ends the LP search of
# RENS; presolve leaves the dominated columns of a leader part alone.
beers_test_executable(beers-test-root-relaxation-points
  TestRootRelaxationPoints.cpp)
beers_test(NAME beers_unit_root_relaxation_points
  COMMAND beers-test-root-relaxation-points)
