# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

# A consumer of the installed package: builds one example, a program that
# includes headers by upstream HiGHS's spellings, a program that includes
# the options class by its Beers path and a program that includes the
# headers of the branch-and-bound layer a user extension includes against
# the install tree through find_package(beers) (ctest
# beers_install_consumer, check_install_consumer.cmake).
cmake_minimum_required(VERSION 3.15)
project(beers_install_consumer LANGUAGES CXX)

find_package(beers REQUIRED CONFIG)

add_executable(bilevel_user_heuristic "${BEERS_EXAMPLE_SOURCE}")
target_compile_features(bilevel_user_heuristic PRIVATE cxx_std_17)
target_link_libraries(bilevel_user_heuristic PRIVATE beers::beers)

add_executable(highs_spellings "${CMAKE_CURRENT_SOURCE_DIR}/highs_spellings.cpp")
target_compile_features(highs_spellings PRIVATE cxx_std_17)
target_link_libraries(highs_spellings PRIVATE beers::beers)

add_executable(options_header "${CMAKE_CURRENT_SOURCE_DIR}/options_header.cpp")
target_compile_features(options_header PRIVATE cxx_std_17)
target_link_libraries(options_header PRIVATE beers::beers)

add_executable(bnb_extension "${CMAKE_CURRENT_SOURCE_DIR}/bnb_extension.cpp")
target_compile_features(bnb_extension PRIVATE cxx_std_17)
target_link_libraries(bnb_extension PRIVATE beers::beers)
