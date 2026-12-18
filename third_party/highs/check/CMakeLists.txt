include(CTest)

# HIGHS_DIR in HCheckConfig.h is the root of the vendored HiGHS tree,
# where the upstream tests find check/instances.  HCheckConfig.h.in
# spells it @CMAKE_SOURCE_DIR@, so the variable is set for this call.
function(beers_configure_check_config)
  set(CMAKE_SOURCE_DIR "${PROJECT_SOURCE_DIR}/third_party/highs")
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/HCheckConfig.h.in
    ${HIGHS_BINARY_DIR}/HCheckConfig.h)
endfunction()


if (NOT FAST_BUILD OR ALL_TESTS)
  # prepare Catch library
  set(CATCH_INCLUDE_DIR ${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch)
  add_library(Catch INTERFACE)
  target_include_directories(Catch INTERFACE ${CATCH_INCLUDE_DIR})

  beers_configure_check_config()

  # Make test executable
  set(TEST_SOURCES
      TestAlienBasis.cpp
      TestBasis.cpp
      TestBasisSolves.cpp
      TestCallbacks.cpp
      TestCheckSolution.cpp
      TestDualize.cpp
      TestEkk.cpp
      TestFactor.cpp
      TestFilereader.cpp
      TestHighsCDouble.cpp
      TestHighsGFkSolve.cpp
      TestHighsHash.cpp
      TestHighsHessian.cpp
      TestHighsIntegers.cpp
      TestHighsModel.cpp
      TestHighsParallel.cpp
      TestHighsRbTree.cpp
      TestHighsSparseMatrix.cpp
      TestHighsVersion.cpp
      TestHSet.cpp
      TestInfo.cpp
      TestIO.cpp
      TestIpm.cpp
      TestIpx.cpp
      TestLogging.cpp
      TestLPFileFormat.cpp
      TestLpModification.cpp
      TestLpOrientation.cpp
      TestLpSolvers.cpp
      TestLpValidation.cpp
      TestMain.cpp
      TestMipSolver.cpp
      TestNames.cpp
      TestOptions.cpp
      TestPresolve.cpp
      TestPresolveRules.cpp
      TestRays.cpp
      TestRunData.cpp
      TestSemiVariables.cpp
      TestSetup.cpp
      TestSort.cpp
      TestSpecialLps.cpp
      TestThrow.cpp
      TestTspSolver.cpp
      TestUserScale.cpp
      Avgas.cpp)


  add_executable(unit_tests ${TEST_SOURCES})

  set_target_properties(unit_tests PROPERTIES UNITY_BUILD OFF)

  # After LTO inlining, unit_tests references pthread_create directly (the
  # task scheduler's worker threads).  highs links Threads::Threads PRIVATE;
  # before glibc 2.34 pthread_create lives in libpthread, and GNU ld will
  # not resolve it through libhighs's DT_NEEDED entry ("DSO missing from
  # command line").
  find_package(Threads REQUIRED)
  target_link_libraries(unit_tests Threads::Threads)


  if (UNIX)
      target_compile_options(unit_tests PRIVATE "-Wno-unused-variable")
      target_compile_options(unit_tests PRIVATE "-Wno-unused-const-variable")
  endif()

  if (FAST_BUILD)
    target_link_libraries(unit_tests highs Catch)
  else()
    target_link_libraries(unit_tests libhighs Catch)
  endif()

  include(GNUInstallDirs)
  if(APPLE)
      set_target_properties(unit_tests PROPERTIES INSTALL_RPATH
      "@loader_path/../${CMAKE_INSTALL_LIBDIR};@loader_path")
  elseif(UNIX)
      cmake_path(RELATIVE_PATH CMAKE_INSTALL_FULL_LIBDIR
          BASE_DIRECTORY ${CMAKE_INSTALL_FULL_BINDIR}
          OUTPUT_VARIABLE libdir_relative_path)
      set_target_properties(unit_tests PROPERTIES 
      INSTALL_RPATH "$ORIGIN/${libdir_relative_path}")
  endif()


  # Check whether test executable builds OK.
  if (NOT HIGHS_COVERAGE)
    add_test(NAME unit-test-build
            COMMAND ${CMAKE_COMMAND}
                    --build ${HIGHS_BINARY_DIR}
                    --target unit_tests
                    #  --config ${CMAKE_BUILD_TYPE}
            )

    # Avoid that several build jobs try to concurretly build.
    set_tests_properties(unit-test-build
                        PROPERTIES
                        RESOURCE_LOCK unittestbin)
    # The build relinks the shared library that every test program loads:
    # every test depends on it, so none starts while it runs in the same
    # ctest run.  A run that does not select it (ctest -R <name>) does not
    # build; it tests the tree as last built.

    # create a binary running all the tests in the executable
    add_test(NAME unit_tests_all COMMAND unit_tests --success)
    set_tests_properties(unit_tests_all
                        PROPERTIES
                        DEPENDS unit-test-build)
    set_tests_properties(unit_tests_all PROPERTIES TIMEOUT 10000) 
  else()
    add_test(NAME unit_tests_all COMMAND unit_tests --success)
    set_tests_properties(unit_tests_all PROPERTIES TIMEOUT 10000) 
  endif()
  # unit_tests_all and beers_lp_conformance_highs_suite (beers/check) run
  # the same cases, and many cases write and delete fixed file names in the
  # working directory, so each entry runs in its own directory for ctest -j.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/unit_tests_all")
  set_tests_properties(unit_tests_all PROPERTIES
                       WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/unit_tests_all")

  # An individual test can be added with the command below but the approach
  # above with a single add_test for all the unit tests automatically detects all
  # TEST_CASEs in the source files specified in TEST_SOURCES. Do not define any
  # tests in TestMain.cpp and do not define CATCH_CONFIG_MAIN anywhere else.
  # add_test(NAME correct-print-test COMMAND unit_tests correct-print)

  # --------------------------------------
  # Another way of adding the tests. Needs a script from github repo and a
  # Catch2 installation. So add tests manually if there is no build issues.
  # catch_discover_tests(unit_test)

endif()

# Upstream's suite and its build carry the label upstream (ctest -LE
# upstream leaves them out); beers/check registers the suite's run under
# the Beers LP engine (beers/check/registration/helpers.cmake names the
# labels).
foreach(_test unit-test-build unit_tests_all)
  if(TEST ${_test})
    set_property(TEST ${_test} APPEND PROPERTY LABELS upstream)
  endif()
endforeach()

# Every test in this directory runs a program linked against the library,
# which unit-test-build may relink: none starts before that build has
# finished when both are in the run.
get_property(_check_tests DIRECTORY PROPERTY TESTS)
list(REMOVE_ITEM _check_tests unit-test-build)
if(_check_tests)
  set_property(TEST ${_check_tests} APPEND PROPERTY
               DEPENDS unit-test-build)
endif()
