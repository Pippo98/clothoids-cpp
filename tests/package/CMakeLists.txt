# A program using clothoids as an external project, built by the CI:
#
#   cmake -S tests/package -B build-package -DCMAKE_PREFIX_PATH=<install prefix>
#   cmake -S tests/package -B build-package -DCLOTHOIDS_PACKAGE_MODE=fetchcontent \
#         -DCLOTHOIDS_SOURCE_DIR=<checkout>
cmake_minimum_required(VERSION 3.25)
project(clothoids_package_test LANGUAGES CXX)

set(CLOTHOIDS_PACKAGE_MODE find_package CACHE STRING "find_package or fetchcontent")

if(CLOTHOIDS_PACKAGE_MODE STREQUAL "fetchcontent")
  include(FetchContent)
  FetchContent_Declare(clothoids SOURCE_DIR ${CLOTHOIDS_SOURCE_DIR})
  FetchContent_MakeAvailable(clothoids)
  # only the libraries are part of the subproject
  foreach(target clothoids_tests_static example_g2_hermite clothoids_c)
    if(TARGET ${target})
      message(FATAL_ERROR "the subproject defines ${target}")
    endif()
  endforeach()
else()
  find_package(clothoids 0.2 REQUIRED)
endif()

enable_testing()
foreach(target clothoids clothoids_static clothoids_shared)
  add_executable(consumer_${target} main.cpp)
  target_link_libraries(consumer_${target} PRIVATE clothoids::${target})
  add_test(NAME consumer_${target} COMMAND consumer_${target})
endforeach()
