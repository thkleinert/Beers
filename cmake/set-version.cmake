# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT
#
# Derived from HiGHS 1.15.1 cmake/set-version.cmake; modified for Beers.
# HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
# see third_party/highs/LICENSE.txt.

function(set_version VERSION BASE_DIR)
  if(DEFINED ENV{HIGHS_MAJOR} AND DEFINED ENV{HIGHS_MINOR})
    set(MAJOR $ENV{HIGHS_MAJOR})
    set(MINOR $ENV{HIGHS_MINOR})
  else()
    # Get Major and Minor and maybe Patch from third_party/highs/Version.txt
    file(STRINGS "${BASE_DIR}/Version.txt" VERSION_STR)
    foreach(STR ${VERSION_STR})
      if(${STR} MATCHES "HIGHS_MAJOR=(.*)")
        set(MAJOR ${CMAKE_MATCH_1})
      elseif(${STR} MATCHES "HIGHS_MINOR=(.*)")
        set(MINOR ${CMAKE_MATCH_1})
      elseif(${STR} MATCHES "HIGHS_PATCH=(.*)")
        set(PATCH ${CMAKE_MATCH_1})
      endif()
    endforeach()
  endif()

  if(DEFINED ENV{HIGHS_PATCH})
    set(PATCH $ENV{HIGHS_PATCH})
  elseif(NOT DEFINED PATCH)
    set(PATCH 999)
  endif()

  set(${VERSION} "${MAJOR}.${MINOR}.${PATCH}" PARENT_SCOPE)
endfunction()