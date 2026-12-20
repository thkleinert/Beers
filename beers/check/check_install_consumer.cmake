# ctest beers_install_consumer: install the build tree into a fresh prefix,
# check that the licence and notice files are installed and that every
# licence or notice file of the source tree is listed, check that the
# installed headers are self-contained (check_installed_headers.py), build
# beers/examples/bilevel_user_heuristic.cpp,
# install_consumer/highs_spellings.cpp, install_consumer/options_header.cpp
# and install_consumer/bnb_extension.cpp against the install tree through
# find_package(beers) and run all four.
#
# NOTICES is BEERS_INSTALLED_NOTICES of the top-level CMakeLists.txt
# (<source path>=<installed name> entries) and TEST_ONLY_LICENCES is
# BEERS_TEST_ONLY_LICENCES (licence files of code that only the tests
# use), both joined with ","; DOC_DIR is CMAKE_INSTALL_DOCDIR.
#
# The scan of the source tree finds separately named licence and notice
# files: a file whose name starts with LICENSE, LICENCE, COPYING, NOTICE or
# COPYRIGHT (any case), followed by nothing or by ".", "_" or "-".  It
# walks the whole source tree except .git, node_modules (the website's
# build dependencies) and every CMake build tree (a directory holding a
# CMakeCache.txt, BUILD_DIR among them, with the pristine HiGHS copy that
# a build fetches for the tests under _deps/).  A notice that lives only
# in the header of a source file, or in a file named otherwise (such as
# THIRD_PARTY_NOTICES.md), is not found.
#
# cmake -DBUILD_DIR=... -DSOURCE_DIR=... -DWORK_DIR=... -DPYTHON=...
#       -DCXX_COMPILER=... -DGENERATOR=... -DINSTANCE=... -DDOC_DIR=...
#       -DNOTICES=... -DTEST_ONLY_LICENCES=... -P <this file>

foreach(_var BUILD_DIR SOURCE_DIR WORK_DIR PYTHON CXX_COMPILER GENERATOR INSTANCE
             DOC_DIR NOTICES TEST_ONLY_LICENCES)
  if(NOT DEFINED ${_var})
    message(FATAL_ERROR "check_install_consumer.cmake: ${_var} is not set")
  endif()
endforeach()

function(_run what)
  execute_process(COMMAND ${ARGN} RESULT_VARIABLE _rc
                  OUTPUT_VARIABLE _out ERROR_VARIABLE _out)
  if(NOT _rc EQUAL 0)
    message("${_out}")
    message(FATAL_ERROR "${what} failed (${_rc})")
  endif()
  set(_last_output "${_out}" PARENT_SCOPE)
endfunction()

set(_prefix "${WORK_DIR}/prefix")
set(_consumer "${WORK_DIR}/consumer")
file(REMOVE_RECURSE "${WORK_DIR}")

_run("install" ${CMAKE_COMMAND} --install "${BUILD_DIR}" --prefix "${_prefix}")

# The licence and notice files: each one of NOTICES is installed into the
# documentation directory, byte-identical to its source.
if(DOC_DIR STREQUAL "")
  message(FATAL_ERROR "CMAKE_INSTALL_DOCDIR is empty, so the licence and "
                      "notice files are not installed")
endif()
if(IS_ABSOLUTE "${DOC_DIR}")
  set(_docdir "${DOC_DIR}")
else()
  set(_docdir "${_prefix}/${DOC_DIR}")
endif()
string(REPLACE "," ";" _notices "${NOTICES}")
set(_notice_sources)
set(_notice_missing)
foreach(_notice ${_notices})
  string(REPLACE "=" ";" _notice "${_notice}")
  list(GET _notice 0 _notice_source)
  list(GET _notice 1 _notice_name)
  list(APPEND _notice_sources "${_notice_source}")
  set(_installed "${_docdir}/${_notice_name}")
  if(NOT EXISTS "${_installed}")
    list(APPEND _notice_missing "${_notice_name} (missing)")
  else()
    file(SHA256 "${_installed}" _installed_hash)
    file(SHA256 "${SOURCE_DIR}/${_notice_source}" _source_hash)
    if(NOT _installed_hash STREQUAL _source_hash)
      list(APPEND _notice_missing
           "${_notice_name} (differs from ${_notice_source})")
    endif()
  endif()
endforeach()
if(_notice_missing)
  string(REPLACE ";" "\n  " _notice_missing "${_notice_missing}")
  message(FATAL_ERROR "licence and notice files not installed in "
                      "${_docdir}:\n  ${_notice_missing}")
endif()

# Every licence or notice file of the source tree (the scan described at
# the top) is one of NOTICES or one of TEST_ONLY_LICENCES: code added with
# its own licence file fails here until that file is in
# BEERS_INSTALLED_NOTICES.
set(_notice_name_regex
    "^([Ll][Ii][Cc][Ee][Nn][CcSs][Ee]|[Cc][Oo][Pp][Yy][Ii][Nn][Gg]|[Nn][Oo][Tt][Ii][Cc][Ee]|[Cc][Oo][Pp][Yy][Rr][Ii][Gg][Hh][Tt])([._-].*)?$")
get_filename_component(_build_dir_real "${BUILD_DIR}" REALPATH)
function(_scan_notice_files dir out)
  set(_found)
  file(GLOB _children LIST_DIRECTORIES true "${dir}/*")
  foreach(_child ${_children})
    get_filename_component(_name "${_child}" NAME)
    if(IS_DIRECTORY "${_child}")
      get_filename_component(_child_real "${_child}" REALPATH)
      if(IS_SYMLINK "${_child}" OR _name STREQUAL ".git"
         OR _name STREQUAL "node_modules"
         OR _child_real STREQUAL _build_dir_real
         OR EXISTS "${_child}/CMakeCache.txt")
        continue()
      endif()
      _scan_notice_files("${_child}" _below)
      list(APPEND _found ${_below})
    elseif(_name MATCHES "${_notice_name_regex}")
      list(APPEND _found "${_child}")
    endif()
  endforeach()
  set(${out} ${_found} PARENT_SCOPE)
endfunction()
string(REPLACE "," ";" _test_only "${TEST_ONLY_LICENCES}")
_scan_notice_files("${SOURCE_DIR}" _tree_notices)
set(_unlisted)
foreach(_path ${_tree_notices})
  file(RELATIVE_PATH _file "${SOURCE_DIR}" "${_path}")
  list(FIND _notice_sources "${_file}" _installed_at)
  list(FIND _test_only "${_file}" _test_only_at)
  if(_installed_at EQUAL -1 AND _test_only_at EQUAL -1)
    list(APPEND _unlisted "${_file}")
  endif()
endforeach()
if(_unlisted)
  string(REPLACE ";" "\n  " _unlisted "${_unlisted}")
  message(FATAL_ERROR "licence and notice files of the source tree that are "
                      "neither installed (BEERS_INSTALLED_NOTICES) nor used "
                      "by the tests only (BEERS_TEST_ONLY_LICENCES):\n  "
                      "${_unlisted}")
endif()
list(LENGTH _notices _notice_count)
message("install consumer: ${_notice_count} licence and notice files in ${_docdir}")

_run("installed header check" ${PYTHON}
     "${SOURCE_DIR}/beers/check/check_installed_headers.py"
     --prefix "${_prefix}" --source "${SOURCE_DIR}" --build "${BUILD_DIR}")
message("${_last_output}")

_run("consumer configure" ${CMAKE_COMMAND}
     -S "${SOURCE_DIR}/beers/check/install_consumer" -B "${_consumer}"
     -G "${GENERATOR}"
     -DCMAKE_BUILD_TYPE=Release
     "-DCMAKE_CXX_COMPILER=${CXX_COMPILER}"
     "-DCMAKE_PREFIX_PATH=${_prefix}"
     "-DBEERS_EXAMPLE_SOURCE=${SOURCE_DIR}/beers/examples/bilevel_user_heuristic.cpp")
_run("consumer build" ${CMAKE_COMMAND} --build "${_consumer}")

find_program(_example bilevel_user_heuristic PATHS "${_consumer}"
             PATH_SUFFIXES Release NO_DEFAULT_PATH)
if(NOT _example)
  message(FATAL_ERROR "the consumer build made no bilevel_user_heuristic")
endif()
_run("example run" "${_example}" "${INSTANCE}" 60)
if(NOT _last_output MATCHES "leader-bound-walk: [1-9][0-9]* call")
  message("${_last_output}")
  message(FATAL_ERROR "the example ran without a call of its heuristic")
endif()
find_program(_spellings highs_spellings PATHS "${_consumer}"
             PATH_SUFFIXES Release NO_DEFAULT_PATH)
if(NOT _spellings)
  message(FATAL_ERROR "the consumer build made no highs_spellings")
endif()
_run("upstream spellings run" "${_spellings}")
find_program(_options_header options_header PATHS "${_consumer}"
             PATH_SUFFIXES Release NO_DEFAULT_PATH)
if(NOT _options_header)
  message(FATAL_ERROR "the consumer build made no options_header")
endif()
_run("options header run" "${_options_header}")
find_program(_bnb_extension bnb_extension PATHS "${_consumer}"
             PATH_SUFFIXES Release NO_DEFAULT_PATH)
if(NOT _bnb_extension)
  message(FATAL_ERROR "the consumer build made no bnb_extension")
endif()
_run("branch-and-bound extension run" "${_bnb_extension}")
message("install consumer: built and ran against ${_prefix}")
