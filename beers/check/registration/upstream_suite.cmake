# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

# ---------------------------------------------------------------------------
# Beers tests of upstream's unit test program and of the in-tree LP side
# against pristine HiGHS 1.15.1.  Included by beers/check/CMakeLists.txt
# before its BUILD_BEERS and Python conditions: they are registered
# whenever upstream's suite is (the first) and with
# BEERS_PRISTINE_LP_REFERENCE and a Python interpreter (the second), and
# they do not use the registration helpers.
# ---------------------------------------------------------------------------
# Upstream's unit tests (third_party/highs/check, program unit_tests)
# against the Beers LP engine (the solver objects' simplex solver under
# bilevel_simplex_solver=beers-lp, TestMain.cpp), without the cases that
# check what only the built-in simplex does
# (beers/docs/simplex_interface.md, "Selection"): the densities of the
# simplex statistics, which the engine does
# not measure, the built-in's own iteration counts and vertex, and its ray
# construction. Their implementation-neutral forms run under both simplex
# solvers (TestBeersSimplexNeutral.cpp).  Many cases write and delete
# fixed file names in the working directory, so the run has its own.
if(TARGET unit_tests)
  set(_beers_lp_spec "")
  foreach(_case
      user-small-cost-scale Rays Rays-galenet Rays-464a get-fixed-lp
      simplex-stats
      filereader-edge-cases check-set-lp-solution)
    string(APPEND _beers_lp_spec " ~\"${_case}\"")
  endforeach()
  string(STRIP "${_beers_lp_spec}" _beers_lp_spec)
  file(MAKE_DIRECTORY
       "${CMAKE_CURRENT_BINARY_DIR}/beers_lp_conformance_highs_suite")
  add_test(NAME beers_lp_conformance_highs_suite
           COMMAND unit_tests --simplex-solver beers-lp "${_beers_lp_spec}")
  set_tests_properties(beers_lp_conformance_highs_suite PROPERTIES
                       TIMEOUT 10000 LABELS "beers_lp_conformance;beers_unit"
                       WORKING_DIRECTORY
                       "${CMAKE_CURRENT_BINARY_DIR}/beers_lp_conformance_highs_suite")
endif()

if(BEERS_PRISTINE_LP_REFERENCE)
  # One LP solve sequence on a raw Highs, compiled against the in-tree HiGHS
  # here and against pristine 1.15.1 in the reference sub-build
  # (beers/cmake/pristine-lp-reference.cmake): the outputs must be
  # identical.  The agreement runs are in the slow tier.
  add_executable(beers-lp-sequence-driver LpSequenceDriver.cpp)
  target_link_libraries(beers-lp-sequence-driver PRIVATE highs)
  # Selects the built-in simplex, the solver the reference checks.
  target_compile_definitions(beers-lp-sequence-driver PRIVATE
    BEERS_LP_SEQUENCE_IN_TREE)
  # pthread_create after LTO before glibc 2.34 (see unit_tests in
  # third_party/highs/check/CMakeLists.txt).
  find_package(Threads REQUIRED)
  target_link_libraries(beers-lp-sequence-driver PRIVATE Threads::Threads)
  set_target_properties(beers-lp-sequence-driver PROPERTIES UNITY_BUILD OFF)
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    foreach(_mode run optimizelp)
      add_test(NAME beers_untuned_lp_agreement_${_mode}
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_untuned_agreement.py"
          "$<TARGET_FILE:beers-lp-sequence-driver>" "${BEERS_PRISTINE_SEQUENCE_DRIVER}"
          ${_mode} "${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
      set_tests_properties(beers_untuned_lp_agreement_${_mode} PROPERTIES
                           TIMEOUT 900 LABELS "beers_unit;beers_slow")
    endforeach()
  endif()
endif()
