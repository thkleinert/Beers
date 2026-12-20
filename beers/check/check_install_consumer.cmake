# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

# ctest beers_install_consumer: install the build tree below a fresh root
# and each install component below a root of its own (DESTDIR installs
# with the prefix /beers, so that absolute install directories stay inside
# the root), check that the
# components together hold exactly the files of the full install, that no
# component is empty and that each component holds the licence and notice
# files, check that every licence or notice file of the source tree is
# listed, check that the headers installed by the libs component are
# self-contained (check_installed_headers.py), build
# beers/examples/bilevel_user_heuristic.cpp,
# install_consumer/highs_spellings.cpp, install_consumer/options_header.cpp
# and install_consumer/bnb_extension.cpp against the libs prefix alone
# through find_package(beers) and run all four.
#
# NOTICES is BEERS_INSTALLED_NOTICES of the top-level CMakeLists.txt
# (<source path>=<installed name> entries), TEST_ONLY_LICENCES is
# BEERS_TEST_ONLY_LICENCES (licence files of code that only the tests
# use) and COMPONENTS is BEERS_INSTALL_COMPONENTS, all joined with ",";
# DOC_DIR is CMAKE_INSTALL_DOCDIR, relative to the prefix or absolute.
#
# The component check: a file of the full install that no component
# installs comes from an install() rule without a COMPONENT (CMake puts it
# into the component "Unspecified") or with a component outside
# COMPONENTS, and fails the test.  Each component,
# the libs component with its HiGHS-derived headers as much as the
# component with an executable or a library, holds every file of NOTICES.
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
#       -DNOTICES=... -DTEST_ONLY_LICENCES=... -DCOMPONENTS=...
#       -P <this file>

foreach(_var BUILD_DIR SOURCE_DIR WORK_DIR PYTHON CXX_COMPILER GENERATOR INSTANCE
             DOC_DIR NOTICES TEST_ONLY_LICENCES COMPONENTS)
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

# Every install goes below a root of its own through DESTDIR, with the
# install prefix _prefix: an absolute install directory (such as an
# absolute CMAKE_INSTALL_DOCDIR) stays inside the root as well.
set(_prefix "/beers")
set(_consumer "${WORK_DIR}/consumer")
file(REMOVE_RECURSE "${WORK_DIR}")

if(DOC_DIR STREQUAL "")
  message(FATAL_ERROR "CMAKE_INSTALL_DOCDIR is empty, so the licence and "
                      "notice files are not installed")
endif()

# The place of an absolute install path below the root of a DESTDIR
# install (DESTDIR drops a drive letter).
function(_in_root root path out)
  if(path MATCHES "^[A-Za-z]:(.*)$")
    set(path "${CMAKE_MATCH_1}")
  endif()
  set(${out} "${root}${path}" PARENT_SCOPE)
endfunction()

# Install the build (all components, or the one named) below root.
function(_install_into root what)
  _run("${what}" ${CMAKE_COMMAND} -E env "DESTDIR=${root}"
       ${CMAKE_COMMAND} --install "${BUILD_DIR}" --prefix "${_prefix}" ${ARGN})
endfunction()

# The files below a root (symbolic links included), relative to it.
function(_installed_files root out)
  file(GLOB_RECURSE _files LIST_DIRECTORIES false RELATIVE "${root}"
       "${root}/*")
  list(SORT _files)
  set(${out} ${_files} PARENT_SCOPE)
endfunction()

# The licence and notice files: each one of NOTICES is installed into the
# documentation directory below root, byte-identical to its source.
string(REPLACE "," ";" _notices "${NOTICES}")
set(_notice_sources)
foreach(_notice ${_notices})
  string(REPLACE "=" ";" _notice "${_notice}")
  list(GET _notice 0 _notice_source)
  list(APPEND _notice_sources "${_notice_source}")
endforeach()
function(_check_notices root what)
  if(IS_ABSOLUTE "${DOC_DIR}")
    _in_root("${root}" "${DOC_DIR}" _docdir)
  else()
    _in_root("${root}" "${_prefix}/${DOC_DIR}" _docdir)
  endif()
  set(_notice_missing)
  foreach(_notice ${_notices})
    string(REPLACE "=" ";" _notice "${_notice}")
    list(GET _notice 0 _notice_source)
    list(GET _notice 1 _notice_name)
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
    message(FATAL_ERROR "licence and notice files not installed by ${what} "
                        "in ${_docdir}:\n  ${_notice_missing}")
  endif()
endfunction()

set(_full_root "${WORK_DIR}/full")
_install_into("${_full_root}" "install")
_check_notices("${_full_root}" "the full install")
_installed_files("${_full_root}" _full_files)

# The install components: each one installed below a root of its own is
# not empty and holds the licence and notice files; together they hold
# exactly the files of the full install.
string(REPLACE "," ";" _components "${COMPONENTS}")
list(FIND _components "libs" _libs_at)
if(_libs_at EQUAL -1)
  message(FATAL_ERROR "the install components (${COMPONENTS}) have no libs")
endif()
set(_component_files)
foreach(_component ${_components})
  set(_component_root "${WORK_DIR}/component-${_component}")
  _install_into("${_component_root}" "install of component ${_component}"
                --component "${_component}")
  _installed_files("${_component_root}" _files)
  if(NOT _files)
    message(FATAL_ERROR "the install component ${_component} is empty")
  endif()
  _check_notices("${_component_root}" "component ${_component}")
  list(LENGTH _files _count)
  message("install consumer: component ${_component}: ${_count} files")
  list(APPEND _component_files ${_files})
endforeach()
list(REMOVE_DUPLICATES _component_files)
set(_in_no_component ${_full_files})
list(REMOVE_ITEM _in_no_component ${_component_files})
set(_in_component_only ${_component_files})
list(REMOVE_ITEM _in_component_only ${_full_files})
if(_in_no_component)
  string(REPLACE ";" "\n  " _in_no_component "${_in_no_component}")
  message(FATAL_ERROR "files of the full install that no install component "
                      "(${COMPONENTS}) holds; their install() rule names no "
                      "COMPONENT or one outside (${COMPONENTS}):\n  "
                      "${_in_no_component}")
endif()
if(_in_component_only)
  string(REPLACE ";" "\n  " _in_component_only "${_in_component_only}")
  message(FATAL_ERROR "files of an install component that the full install "
                      "lacks:\n  ${_in_component_only}")
endif()
list(LENGTH _full_files _full_count)
list(LENGTH _notices _notice_count)
message("install consumer: ${_full_count} files in the full install, each in "
        "a component; ${_notice_count} licence and notice files in every "
        "component")
_in_root("${WORK_DIR}/component-libs" "${_prefix}" _libs_prefix)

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

_run("installed header check" ${PYTHON}
     "${SOURCE_DIR}/beers/check/check_installed_headers.py"
     --prefix "${_libs_prefix}" --source "${SOURCE_DIR}" --build "${BUILD_DIR}")
message("${_last_output}")

_run("consumer configure" ${CMAKE_COMMAND}
     -S "${SOURCE_DIR}/beers/check/install_consumer" -B "${_consumer}"
     -G "${GENERATOR}"
     -DCMAKE_BUILD_TYPE=Release
     "-DCMAKE_CXX_COMPILER=${CXX_COMPILER}"
     "-DCMAKE_PREFIX_PATH=${_libs_prefix}"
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
message("install consumer: built and ran against ${_libs_prefix}")
