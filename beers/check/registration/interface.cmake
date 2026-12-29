# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

# ---------------------------------------------------------------------------
# Interface, options, input and output
#
# Command-line and option checks, input files that are refused, start
# solutions, the installed package and the repository checks.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

beers_test_executable(beers-test-follower-unboundedness
  TestFollowerUnboundedness.cpp)
beers_test(NAME beers_unit_follower_unboundedness COMMAND beers-test-follower-unboundedness)
# The script gives each of its solves a wall-clock timeout (5 to 25 s).
beers_test(NAME beers_follower_unboundedness_cli
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_follower_unboundedness.py"
                   "$<TARGET_FILE:beers>"
  TIMING)

# Compile the actual certificate routine with unsafe arithmetic flags.
# Rename its public symbol so these binaries cannot use the safe library copy.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    # Clang 19 and recent Apple Clang diagnose infinity in the shared
    # headers under these deliberately unsafe flags. Keep the diagnostic
    # everywhere else; these two tests verify that the routine refuses
    # to certify before inspecting bounds in either unsafe mode.
    check_cxx_compiler_flag("-Werror=nan-infinity-disabled"
      BEERS_HAS_NAN_INFINITY_WARNING)
  endif()
  foreach(_mode fast finite)
    set(_target "beers-test-follower-unboundedness-${_mode}")
    # The harness constructs an infinite bound, so compile it normally;
    # only the separately renamed certificate routine needs unsafe flags.
    set(_unsafe_routine "${_target}-routine")
    add_library(${_unsafe_routine} OBJECT
      "${PROJECT_SOURCE_DIR}/beers/core/follower_unboundedness.cpp")
    target_link_libraries(${_unsafe_routine} PRIVATE beers::beers)
    target_compile_features(${_unsafe_routine} PRIVATE cxx_std_17)
    target_compile_definitions(${_unsafe_routine} PRIVATE
      check_follower_unboundedness=beers_unsafe_follower_unboundedness_check)
    set_target_properties(${_unsafe_routine} PROPERTIES UNITY_BUILD OFF)
    add_executable(${_target} TestFollowerUnboundednessArithmetic.cpp
      $<TARGET_OBJECTS:${_unsafe_routine}>)
    target_link_libraries(${_target} PRIVATE beers::beers)
    target_compile_features(${_target} PRIVATE cxx_std_17)
    target_compile_definitions(${_target} PRIVATE
      check_follower_unboundedness=beers_unsafe_follower_unboundedness_check)
    set_target_properties(${_target} PROPERTIES UNITY_BUILD OFF)
    if(_mode STREQUAL "fast")
      target_compile_options(${_unsafe_routine} PRIVATE -ffast-math)
    else()
      target_compile_options(${_unsafe_routine} PRIVATE -ffinite-math-only)
    endif()
    if(BEERS_HAS_NAN_INFINITY_WARNING)
      target_compile_options(${_unsafe_routine} PRIVATE -Wno-nan-infinity-disabled)
    endif()
    beers_test(NAME "beers_follower_unboundedness_${_mode}_arithmetic" COMMAND ${_target})
  endforeach()
endif()

# A start solution through read_solution_file (Highs::
# completeSolutionFromDiscreteAssignment): the solver's own optimal point,
# read back, is a feasible MIP start under -r lp-lp and -r mip-lp; a point
# outside its bounds is not completed (the rest would be a model with
# pairs, not an LP) and is reported as not used; a point with a violated row
# pair whose dual is only small, or with a small negative dual, is not taken.
beers_test(NAME beers_start_solution_file
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_start_solution_file.py"
    "$<TARGET_FILE:beers>"
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
    "${BEERS_INSTANCE_ROOT}/synthetic/synth_row_dual_small"
    "${CMAKE_CURRENT_BINARY_DIR}/start_solution_file")

# Small random bilevel instances against an exact brute force
# (beers/docs/random_bilevel_check.md): the suite panel, one test per arm.
# A wrong answer or a crash fails the test; undecided runs and drift are
# printed.  The instances are generated from fixed seeds at test time and
# kept in the build directory for a failing case.
foreach(_arm mip-lp mip-lp-literature lp-lp lp-lp-literature)
  string(REPLACE "-" "_" _arm_name "${_arm}")
  beers_test(NAME beers_random_bilevel_${_arm_name}
    COMMAND ${Python3_EXECUTABLE}
      "${PROJECT_SOURCE_DIR}/beers/tools/random_bilevel_check.py" run
      --beers "$<TARGET_FILE:beers>" --panel suite --arms ${_arm}
      --time-limit 30
      --keep "${CMAKE_CURRENT_BINARY_DIR}/random_bilevel_${_arm_name}")
endforeach()

# The relaxation flag: without -r the run uses lp-lp; -r lp-lp and
# -r mip-lp both solve with no environment variable; any other -r value is a
# usage error before the instance load.
beers_test(NAME beers_relaxation_mode
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_relaxation_mode.py"
    "$<TARGET_FILE:beers>"
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100")
# The same modes at the C++ entry point: the KktReformulation constructor.
beers_test_executable(beers-test-relaxation-mode TestRelaxationMode.cpp)
beers_test(NAME beers_unit_relaxation_mode
  COMMAND beers-test-relaxation-mode
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100")

# The table of the BEERS_* environment variables and the validation of the
# environment: each kind's values, Solver::solve refusing a malformed value,
# a value out of range and an unknown name (TestEnvironmentSettings.cpp), the
# beers executable refusing them before the instance load
# (check_env_settings_cli.py), and every variable read in the code being in
# the table with its kind and default and in solver_options.md
# (check_env_settings.py).
beers_test_executable(beers-test-environment-settings TestEnvironmentSettings.cpp)
beers_test(NAME beers_unit_environment_settings
  COMMAND beers-test-environment-settings
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
    "${PROJECT_SOURCE_DIR}/beers/docs/solver_options.md")
beers_test(NAME beers_environment_settings_cli
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_env_settings_cli.py"
    "$<TARGET_FILE:beers>"
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
    "${CMAKE_CURRENT_BINARY_DIR}/env_settings_cli")
# The settings that change the search are read once per solve, at its entry
# (beers/util/env_snapshot.h): the snapshot's construction from the table,
# its lifetime across entry calls, and two solves in one process with
# another BEERS_SD_CAPBOUND_MUT giving the results of two fresh processes
# (TestEnvSnapshot.cpp).
beers_test_executable(beers-test-env-snapshot TestEnvSnapshot.cpp THREADS)
beers_test(NAME beers_unit_env_snapshot
  COMMAND beers-test-env-snapshot
    "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdjoint"
  TIMEOUT 120)
beers_test(NAME beers_environment_settings_documented
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_env_settings.py"
    --root "${PROJECT_SOURCE_DIR}")

# --memory-limit: a (near-)zero cap on the open-node storage estimate stops
# the solve at the first node with the dedicated status, reporting bounds
# instead of being killed.  The live available-memory check is not exercised
# here: it only fires for a process holding >= 1 GB.
# Exit code 7: memory limit reached.
beers_instance_test(beers_memory_limit_stop
  "benchmark-mixed-integer/bmilplib_410_8" 30
  --solver-arg=--memory-limit --solver-arg=1e-9
  --expect-exit 7
  --require "Status +Memory limit reached")

# The live display hook (beers/util/log_layout.hpp) with stdout on a
# pseudo-terminal: without a display the tree view's end-of-solve output is
# the piped log's (no chart); with one the chart fits the display's size; a
# stop racing a start waits for it.
if(UNIX AND NOT APPLE)
  beers_test_executable(beers-test-live-display TestLiveDisplay.cpp THREADS)
  target_link_libraries(beers-test-live-display PRIVATE util)
  beers_test(NAME beers_unit_live_display
             COMMAND beers-test-live-display
             TIMEOUT 60)
endif()

# The run log's stream (beers/util/log_layout.hpp): a solve through the
# library with a string stream set writes its run log there and none of it
# to stdout.
if(UNIX)
  beers_test_executable(beers-test-log-stream TestLogStream.cpp THREADS)
  beers_test(NAME beers_log_stream
             LABELS beers_instance
             COMMAND beers-test-log-stream
                     "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
             TIMEOUT 120)
endif()

# The warning about coefficients that magnify the feasibility tolerance: what
# it names and where it starts (TestCoefficientWarning.cpp), and the
# executable's log on an instance file with such a row and on one without.
beers_test_executable(beers-test-coefficient-warning TestCoefficientWarning.cpp)
beers_test(NAME beers_unit_coefficient_warning
  COMMAND beers-test-coefficient-warning
    "${CMAKE_CURRENT_BINARY_DIR}/coefficient_warning")
beers_instance_test(beers_coefficient_warning
  "synthetic/synth_scale_tiny_coefficient" 30 --require-optimal
  --require "WARNING: Row RL has coefficient 1e.06 of X next to 0.001 of Y"
  --require "Tighten the coefficient of X")
# The reader ignores the 5e-10 of the row r1, which is worth 5 at y = 1e10.
# The row is slack at the optimum, so the answer is right all the same.
beers_instance_test(beers_coefficient_warning_ignored
  "synthetic/synth_ignored_coefficient" 30 --require-optimal
  --require "WARNING: Row r1 has coefficient 5e-10 of y, which is ignored")
beers_instance_test(beers_coefficient_warning_absent
  "benchmark-interdiction/hp1.dat-100" 60 --require-optimal
  --forbid "WARNING")

# The settings history of the options object and how a solve reads it
# (sources, refusals, copies, the direct-write refusal).
beers_test_executable(beers-test-options-history TestOptionsHistory.cpp)
beers_test(NAME beers_unit_options_history COMMAND beers-test-options-history)

# Option text with a number is parsed in the classic locale: the same
# results as atof there, and a decimal point under a comma-decimal C
# locale (skipped when none is installed; CI generates de_DE.UTF-8).
beers_test_executable(beers-test-option-text TestOptionText.cpp)
beers_test(NAME beers_unit_option_text COMMAND beers-test-option-text classic)
beers_test(NAME beers_unit_option_text_comma_locale
  COMMAND beers-test-option-text comma
  SKIP_RETURN_CODE 77)

# The numbers of model, solution and auxiliary files are read and written in
# the classic locale: the MPS reader, the LP reader, the
# solution file reader, the auxiliary file parser and the MPS, LP and
# solution writers, under a comma-decimal C locale too (skipped when none
# is installed; CI generates de_DE.UTF-8).
beers_test_executable(beers-test-file-locale TestFileLocale.cpp)
beers_test(NAME beers_unit_file_locale COMMAND beers-test-file-locale classic)
beers_test(NAME beers_unit_file_locale_comma_locale
  COMMAND beers-test-file-locale comma
  SKIP_RETURN_CODE 77)

# A number in a model, solution or auxiliary file that is not one is an
# error naming the line, the section and the text; well-formed numbers,
# with each reader's special forms, read as before.
beers_test_executable(beers-test-file-numbers TestFileNumbers.cpp)
beers_test(NAME beers_unit_file_numbers COMMAND beers-test-file-numbers
  TIMEOUT 120)

# The MPS reader: LI, UI and BV bounds, a file without an RHS section, an
# integer column without bounds, long names and the fixed column layout read
# as they spell; a name with a space is an error naming the line and the
# text, with the advice to replace the blanks; the entry of an undefined row
# is ignored with a warning, whatever the spacing of its line.
beers_test_executable(beers-test-mps-reader TestMpsReader.cpp)
beers_test(NAME beers_unit_mps_reader COMMAND beers-test-mps-reader)

# The feature controls (beers/util/feature_controls.h,
# beers/lp_data/FeatureControlTable.h): option records
# bound to their own object's fields, the environment check of a direct
# Highs solve, the documentation table checked against the registry, and the
# command line (sources in the banner, preset order, options files, usage
# errors).
beers_test_executable(beers-test-feature-controls TestFeatureControls.cpp)
beers_test(NAME beers_unit_feature_controls_options
           COMMAND beers-test-feature-controls options)
beers_test(NAME beers_unit_feature_controls_highs
           COMMAND beers-test-feature-controls highs)
beers_test(NAME beers_unit_feature_controls_docs
           COMMAND beers-test-feature-controls docs
                   "${PROJECT_SOURCE_DIR}/beers/docs/solver_options.md")
beers_test(NAME beers_feature_controls_cli
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_feature_controls.py"
                   "$<TARGET_FILE:beers>"
                   "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
                   "${CMAKE_CURRENT_BINARY_DIR}/feature_controls"
  # its solves run at up to two threads
  PROCESSORS 2)

# Outside third_party/highs/highs/simplex/ the Highs object reaches its simplex only
# through the simplex interface (beers/docs/simplex_interface.md).
beers_test(
  NAME beers_simplex_interface_access
  COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/check_simplex_access.py"
            --root "${PROJECT_SOURCE_DIR}" --self-test
)

# The include edges between the directories of beers/ follow the layer
# order, with the back edges listed one by one; beers/lp includes only
# itself and the standard library; beers/lp and the neutral units of
# beers/lp_iface name nothing of HiGHS (a comment may name the HiGHS
# simplex by that phrase); the beers/util headers
# include only the standard library and two vendored leaf headers.
beers_test(
  NAME beers_layers
  COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/check_layers.py"
            --root "${PROJECT_SOURCE_DIR}" --self-test
)

# Every source file Beers owns opens with the Beers banner, a file derived
# from a HiGHS file with its derivation notice, and no file has a Doxygen
# author tag (check_banners.py lists the files in scope).  Outside a git
# work tree the test is reported as skipped.
beers_test(
  NAME beers_banners
  COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/check_banners.py"
            --root "${PROJECT_SOURCE_DIR}" --self-test
  SKIP_RETURN_CODE 77
)

# The split between the vendored HiGHS block (third_party/highs) and the
# Beers tree: the manifest covers the tree, no vendored file includes a
# beers/ header outside the documented exceptions, and every vendored file
# matches its patch record against HiGHS v1.15.1.  The v1.15.1 files come
# from the pristine tree the LP reference build fetches, else from the git
# tag; with neither the test is reported as skipped, never as passed.
set(_beers_split_upstream "")
if(beers_pristine_highs_SOURCE_DIR)
  set(_beers_split_upstream --upstream "${beers_pristine_highs_SOURCE_DIR}")
endif()
beers_test(
  NAME beers_vendored_split
  COMMAND ${Python3_EXECUTABLE}
            "${PROJECT_SOURCE_DIR}/beers/tools/standalone_split.py" check
            --require-base --root "${PROJECT_SOURCE_DIR}"
            ${_beers_split_upstream}
  SKIP_RETURN_CODE 77
)

# The rename map (beers/tools/rename-map.tsv) is applied: no tracked file
# outside third_party/highs/ carries a name the map replaces.  Outside a
# git work tree the test is reported as skipped.
beers_test(
  NAME beers_split_names
  COMMAND ${Python3_EXECUTABLE}
            "${PROJECT_SOURCE_DIR}/beers/tools/standalone_split.py" names
            --check --root "${PROJECT_SOURCE_DIR}"
  SKIP_RETURN_CODE 77
)

# The self-test of beers/tools/standalone_split.py: every row kind of the
# rename map, the manifest classes, records against the v1.15.1 text with
# the map applied, check, and names --apply-to, on a scratch tree.  Without
# git the test is reported as skipped.
beers_test(
  NAME beers_split_tool
  COMMAND ${Python3_EXECUTABLE}
            "${PROJECT_SOURCE_DIR}/beers/tools/standalone_split.py" selftest
  SKIP_RETURN_CODE 77
)

# Preset feature controls match the documented table; the literature
# branching-point option is checked separately by the same script.
beers_test(
  NAME beers_presets_documented
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_presets.py"
            --presets     "${PROJECT_SOURCE_DIR}/beers/app/presets.cpp"
            --options-doc "${PROJECT_SOURCE_DIR}/beers/docs/solver_options.md"
)

# Version tooling against final, -rc and malformed beers-v* tags, in
# throwaway git repositories under a temporary directory (no remote, so
# neither the repository's own tags nor the network are touched).
find_package(Git QUIET)
if(GIT_FOUND)
  beers_test(
    NAME beers_version_tags
    COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/check_version_tags.sh"
              "${CMAKE_COMMAND}"
              "${PROJECT_SOURCE_DIR}/beers/cmake/beers-version.cmake"
              "${PROJECT_SOURCE_DIR}/beers/tools/check-version-tag.sh"
  )
endif()

# ---------------------------------------------------------------------------
# .aux parser: malformed input must be REFUSED, not silently reinterpreted.
#
# Both stems are byte-identical to synthetic/synth_deadrow except for one
# mangled token.  std::stoll / std::stod alone stop at the first unusable
# character and report success, so "1abc" would parse to 1 and "1.0xyz" to
# 1.0 -- and BOTH files below would solve to completion, reporting an
# optimum for a problem the file does not describe.  The coefficient case is
# the dangerous one: nothing downstream cross-checks it (the counts at least
# get compared against the actual name counts).
#
# The test asserts the diagnostic itself and exit code 1 (the run produced
# no result), not merely a non-zero exit (check_command.py).
function(add_beers_aux_reject NAME PATTERN)
  beers_check_command_test(NAME beers_aux_reject_${NAME}
    EXPECT_EXIT 1 REQUIRE "${PATTERN}"
    COMMAND $<TARGET_FILE:beers>
            -i "${BEERS_INSTANCE_ROOT}/malformed/${NAME}" -t 5
    ${ARGN})
endfunction()
add_beers_aux_reject(aux_bad_count
                   "AUX_FILE_PARSER: Trailing characters after the @NUMVARS")
add_beers_aux_reject(aux_bad_coeff
                   "AUX_FILE_PARSER: Trailing characters in objective coefficient")
# A malformed number in the MPS file of an instance: the reader's error
# names the line, the section and the text, and the run exits with 1.
add_beers_aux_reject(mps_decimal_comma
                   "MPS file line 10, COLUMNS section: cannot convert \"-1,0\" to a number")
# The same in a gzipped MPS file: the message names the file given.
add_beers_aux_reject(mps_gz_decimal_comma
                   "MPS file line 10, COLUMNS section: cannot convert \"-1,0\" to a number; Parser error reading [^ ]*malformed/mps_gz_decimal_comma.mps.gz")
# A name with a space in the MPS file of an instance: the reader's error
# names the line and the text after the row name, and says how to convert
# the file.
add_beers_aux_reject(mps_spaced_names
                   "MPS file line 4, ROWS section: text \"1\" after the row name \"c\"\\. MPS names cannot contain spaces: replace the blanks in the names \\(for example with \"_\"\\) in the MPS file and, for a bilevel instance, in the \\.aux file")
# A follower row name with a space in the .aux file: the name is not found,
# with the advice to replace the blanks.
add_beers_aux_reject(aux_spaced_constraint
                   "Lower-level constraint name not found in instance: RF 2; names cannot contain spaces: replace the blanks \\(for example with \"_\"\\) in the MPS and the \\.aux file")
add_beers_aux_reject(mps_trailing_text
                   "MPS file line 14, RHS section: cannot convert \"100.0abc\" to a number")
# A ranged row, of the leader or the follower: without one of its sides it is
# another problem.  1 <= t + x <= 2 with min t + x has the optimum 1, not 0.
add_beers_aux_reject(ranged_leader_row
                   "the instance has 1 ranged row\\(s\\), with two different finite sides \\(the first is the leader row 'q'\\)")
add_beers_aux_reject(ranged_follower_row
                   "the first is the follower row 'f'")
# A quadratic objective (synth_deadrow with a QUADOBJ, QMATRIX or
# QSECTION section) is refused with one message: Beers solves linear
# bilevel problems.  The last one also has a matrix coefficient of 1e-10,
# which the loader leaves out of the model.
foreach(_quadratic quadratic_objective quadratic_qmatrix quadratic_qsection
    quadratic_small_coefficient)
  add_beers_aux_reject(${_quadratic}
                     "the instance has a quadratic objective, and Beers solves linear bilevel problems only")
endforeach()

# The installed package: install this build into a fresh prefix and each
# install component (BEERS_INSTALL_COMPONENTS) into a prefix of its own,
# check that the components together hold exactly the full install and
# that each of them holds the licence and notice files
# (BEERS_INSTALLED_NOTICES of the top-level CMakeLists.txt), check that
# every include of an installed header resolves in the libs prefix, and
# build and run the example against the libs prefix through
# find_package(beers) (check_install_consumer.cmake).
list(JOIN BEERS_INSTALLED_NOTICES "," _beers_installed_notices)
list(JOIN BEERS_TEST_ONLY_LICENCES "," _beers_test_only_licences)
list(JOIN BEERS_INSTALL_COMPONENTS "," _beers_install_components)
beers_test(NAME beers_install_consumer
           COMMAND ${CMAKE_COMMAND}
             "-DBUILD_DIR=${PROJECT_BINARY_DIR}"
             "-DSOURCE_DIR=${PROJECT_SOURCE_DIR}"
             "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/install_consumer"
             "-DPYTHON=${Python3_EXECUTABLE}"
             "-DCXX_COMPILER=${CMAKE_CXX_COMPILER}"
             "-DGENERATOR=${CMAKE_GENERATOR}"
             "-DINSTANCE=${BEERS_UH_HP1}"
             "-DDOC_DIR=${CMAKE_INSTALL_DOCDIR}"
             "-DNOTICES=${_beers_installed_notices}"
             "-DTEST_ONLY_LICENCES=${_beers_test_only_licences}"
             "-DCOMPONENTS=${_beers_install_components}"
             -P "${CMAKE_CURRENT_SOURCE_DIR}/check_install_consumer.cmake"
  TIMEOUT 600)

# The C interface (beers/c_api/beers_c_api.h), compiled as C, on a problem
# passed from memory.
beers_test_executable(beers-test-c-api TestCApi.c)
beers_test(NAME beers_unit_c_api COMMAND beers-test-c-api)
