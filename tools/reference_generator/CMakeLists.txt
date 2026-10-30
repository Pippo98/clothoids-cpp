# Standalone project with the tools that need the ORIGINAL library:
#   generate_reference   writes tests/data/reference_data.hpp
#   compare_performance  times the same computations with both libraries
#
#   cmake -S tools/reference_generator -B build-refgen \
#         -DCLOTHOIDS_ORIGINAL_DIR=/path/to/ebertolazzi/Clothoids \
#         -DCLOTHOIDS_ORIGINAL_UTILS_SRC=/path/to/original-build/_deps/utilslite-src/src
#   cmake --build build-refgen
#   ./build-refgen/generate_reference tests/data/reference_data.hpp <commit>
#
# CLOTHOIDS_ORIGINAL_DIR must contain the lib/ and lib3rd/ folders produced by
# the original build.
cmake_minimum_required(VERSION 3.21)
project(clothoids_reference_generator LANGUAGES CXX)

set(CLOTHOIDS_ORIGINAL_DIR "" CACHE PATH "Root of a built ebertolazzi/Clothoids checkout")
# The headers installed by the original build are incomplete (Eigen modules are
# missing): point this to <original-build>/_deps/utilslite-src/src.
set(CLOTHOIDS_ORIGINAL_UTILS_SRC "" CACHE PATH "UtilsLite src/ folder fetched by the original build")
if(NOT EXISTS "${CLOTHOIDS_ORIGINAL_DIR}/lib/include/Clothoids.hh")
  message(FATAL_ERROR "Set CLOTHOIDS_ORIGINAL_DIR to a built ebertolazzi/Clothoids checkout")
endif()

add_executable(generate_reference generate_reference.cpp)
target_compile_features(generate_reference PRIVATE cxx_std_20)
target_compile_definitions(generate_reference PRIVATE FMT_HEADER_ONLY)
target_include_directories(generate_reference PRIVATE
  "${CLOTHOIDS_ORIGINAL_UTILS_SRC}"
  "${CLOTHOIDS_ORIGINAL_UTILS_SRC}/Utils"
  "${CLOTHOIDS_ORIGINAL_DIR}/lib/include"
  "${CLOTHOIDS_ORIGINAL_DIR}/lib3rd/include"
  "${CLOTHOIDS_ORIGINAL_DIR}/lib3rd/include/Utils")

foreach(lib Clothoids UtilsLite GenericContainer quarticRootsFlocke)
  find_library(_lib_${lib} NAMES ${lib}
    PATHS "${CLOTHOIDS_ORIGINAL_DIR}/lib/lib" "${CLOTHOIDS_ORIGINAL_DIR}/lib3rd/lib" NO_DEFAULT_PATH REQUIRED)
  target_link_libraries(generate_reference PRIVATE ${_lib_${lib}})
endforeach()

# This project, to compare it with the original.
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../.. clothoids EXCLUDE_FROM_ALL)
# generate_reference also checks that the original reads the files of this project
target_link_libraries(generate_reference PRIVATE clothoids::clothoids)

add_executable(compare_performance compare_performance.cpp)
target_compile_features(compare_performance PRIVATE cxx_std_20)
target_compile_definitions(compare_performance PRIVATE FMT_HEADER_ONLY)
target_include_directories(compare_performance PRIVATE
  "${CLOTHOIDS_ORIGINAL_UTILS_SRC}"
  "${CLOTHOIDS_ORIGINAL_UTILS_SRC}/Utils"
  "${CLOTHOIDS_ORIGINAL_DIR}/lib/include"
  "${CLOTHOIDS_ORIGINAL_DIR}/lib3rd/include"
  "${CLOTHOIDS_ORIGINAL_DIR}/lib3rd/include/Utils")
target_link_libraries(compare_performance PRIVATE clothoids::clothoids)
foreach(lib Clothoids UtilsLite GenericContainer quarticRootsFlocke)
  target_link_libraries(compare_performance PRIVATE ${_lib_${lib}})
endforeach()
