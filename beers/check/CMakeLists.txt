# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

# ---------------------------------------------------------------------------
# CTest cases for Beers, the bilevel solver (binary beers).
#
# The registrations live in registration/: helpers.cmake holds the
# registration helpers (beers_test, beers_instance_test,
# beers_check_command_test, beers_test_executable), and one file per subject
# holds its tests.  An instance test drives the binary through
# check_kkt_bounds.py, which checks the reference optimum in
# reference_optima.txt, the solver's status and the patterns the test names.
# Instances are vendored under instances/.
#
# beers links this build's libbeers directly (RPATH), so no LD_LIBRARY_PATH is
# needed.
# ---------------------------------------------------------------------------

include("${CMAKE_CURRENT_SOURCE_DIR}/registration/upstream_suite.cmake")

if(BUILD_BEERS)
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(NOT Python3_Interpreter_FOUND)
    message(STATUS "Bilevel CTest: python3 not found; skipping bilevel tests")
    return()
  endif()

  set(BEERS_SCRIPT        "${CMAKE_CURRENT_SOURCE_DIR}/check_kkt_bounds.py")
  set(BEERS_INSTANCE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/instances")
  set(BEERS_CHECK_COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/check_command.py")

  include("${CMAKE_CURRENT_SOURCE_DIR}/registration/helpers.cmake")

  # The bilevel primal heuristics that run under -r mip-lp with integer
  # leader columns, and the root's integer cut phase.  A case that tests a
  # tree mechanism under -r mip-lp switches them off (their early incumbents
  # and its bound close the tree it needs; without the completion the stock
  # heuristics do not run on a pair model either); the C++ drivers
  # use the same set (TestUtil.hpp, kMipLpTreeHeuristicsOff).
  # BEERS_MIPLP_TREE_HEUR_OFF_O: as -o pairs; ..._SA: as --solver-arg pairs
  # of check_kkt_bounds.py.
  set(BEERS_MIPLP_TREE_HEUR_OFF_O)
  set(BEERS_MIPLP_TREE_HEUR_OFF_SA)
  foreach(_o bilevel_greedy=off bilevel_padm_root=off bilevel_padm_node=off
             bilevel_dvs_seeded=off bilevel_dvs_root_lp=off
             bilevel_dvs_no_point=off bilevel_root_integer_cuts=off)
    list(APPEND BEERS_MIPLP_TREE_HEUR_OFF_O -o ${_o})
    list(APPEND BEERS_MIPLP_TREE_HEUR_OFF_SA --solver-arg=-o --solver-arg=${_o})
  endforeach()

  # Instance paths shared by the subject files.
  set(BEERS_CHECK_POINTS "${BEERS_INSTANCE_ROOT}/points")
  set(BEERS_UH_GEN "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4")
  set(BEERS_UH_HP1 "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100")
  # the completion is bilevel feasible at the root LP leader here, and the
  # root incumbent survives to the first tree-table row (its Src letter)
  set(BEERS_UH_MIBLP "${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_20_50_0110_15_5")

  # The tests, one file per subject.
  include("${CMAKE_CURRENT_SOURCE_DIR}/registration/instances.cmake")
  include("${CMAKE_CURRENT_SOURCE_DIR}/registration/lp_engine.cmake")
  include("${CMAKE_CURRENT_SOURCE_DIR}/registration/presolve.cmake")
  include("${CMAKE_CURRENT_SOURCE_DIR}/registration/strong_duality.cmake")
  include("${CMAKE_CURRENT_SOURCE_DIR}/registration/tree.cmake")
  include("${CMAKE_CURRENT_SOURCE_DIR}/registration/heuristics.cmake")
  include("${CMAKE_CURRENT_SOURCE_DIR}/registration/mip_layer.cmake")
  include("${CMAKE_CURRENT_SOURCE_DIR}/registration/interface.cmake")
endif()

# Every test here runs a program linked against the library, which the test
# unit-test-build may relink (third_party/highs/check/CMakeLists.txt): none
# starts before that build has finished when both are in the run.
get_property(_beers_tests DIRECTORY PROPERTY TESTS)
if(_beers_tests)
  set_property(TEST ${_beers_tests} APPEND PROPERTY
               DEPENDS unit-test-build)
endif()
# Every test is registered through the helpers, which label its kind.
foreach(_test IN LISTS _beers_tests)
  get_test_property(${_test} LABELS _labels)
  if(NOT "beers_unit" IN_LIST _labels AND NOT "beers_instance" IN_LIST _labels)
    message(FATAL_ERROR "beers/check: test ${_test} has no kind label; "
      "register it with beers_test or beers_instance_test "
      "(registration/helpers.cmake)")
  endif()
endforeach()

# The slow tier: tests that need a long run to show what they check, and the
# serial wall-clock tests, which hold every ctest slot while they run.  CI
# leaves them out of pull requests (ctest -LE beers_slow) and runs them on
# every push to develop and main.  Shorten a test before adding it here;
# a test belongs here when its check needs the long run.  Two more carry the
# label in registration/upstream_suite.cmake: the untuned LP agreement runs
# against pristine HiGHS.
set(_beers_slow_tests
  # A -j 4 tree to 1 000 nodes with the probe's side workers (~65 s in CI).
  beers_bmilplib_410_8_miplp_j4_probe_side_threads
  # A seeded order of two restart lines; the proof needs the whole tree.
  beers_weish11.dat-50_miplp_incumbent_check_probe
  # PADM block solves that end on their wall-clock limits.
  beers_padm_work_wall
  # Every node relaxation through the seam on five instances.
  beers_node_relaxation_seam_correctness
  beers_policy_gate_anchor
  # The dual simplex's fuzz mode: every answer of 2000 trials per seed
  # (its check is the long run of generated LPs).
  beers_unit_lp_dual_simplex_fuzz
  # A pair restart from an incumbent whose check resolves pairs by the
  # probe pass, and its control: the trigger comes after 70 000 nodes.
  beers_interKP-400-100-4-3_miplp_restart_policy
  beers_interKP-400-100-4-3_miplp_restart_policy_off
  # Serial (RUN_SERIAL) wall-clock races.
  beers_node_padm_load_independent)
foreach(_test IN LISTS _beers_slow_tests)
  if(TEST ${_test})
    set_property(TEST ${_test} APPEND PROPERTY LABELS beers_slow)
  endif()
endforeach()
