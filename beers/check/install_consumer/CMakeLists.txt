# A consumer of the installed package: builds one example and a program
# that includes headers by upstream HiGHS's spellings against the install
# tree through find_package(beers) (ctest beers_install_consumer,
# check_install_consumer.cmake).
cmake_minimum_required(VERSION 3.15)
project(beers_install_consumer LANGUAGES CXX)

find_package(beers REQUIRED CONFIG)

add_executable(bilevel_user_heuristic "${BEERS_EXAMPLE_SOURCE}")
target_compile_features(bilevel_user_heuristic PRIVATE cxx_std_17)
target_link_libraries(bilevel_user_heuristic PRIVATE beers::beers)

add_executable(highs_spellings "${CMAKE_CURRENT_SOURCE_DIR}/highs_spellings.cpp")
target_compile_features(highs_spellings PRIVATE cxx_std_17)
target_link_libraries(highs_spellings PRIVATE beers::beers)
