cmake_minimum_required(VERSION 3.25)

project(clothoids
  VERSION 0.2.0
  DESCRIPTION "G2 clothoid curves, G2 Hermite interpolation and clothoid splines"
  LANGUAGES CXX)

option(CLOTHOIDS_BUILD_STATIC     "Build the static library"                ON)
option(CLOTHOIDS_BUILD_SHARED     "Build the shared library"                ON)
option(CLOTHOIDS_BUILD_TESTS      "Build the unit tests (Catch2)"           OFF)
option(CLOTHOIDS_BUILD_EXAMPLES   "Build the examples"                      ${PROJECT_IS_TOP_LEVEL})
option(CLOTHOIDS_BUILD_BENCHMARKS "Build the benchmarks"                    OFF)
option(CLOTHOIDS_BUILD_PYTHON     "Build the Python module (pybind11)"      OFF)
option(CLOTHOIDS_BUILD_MATLAB     "Build the MATLAB MEX interface"          OFF)
option(CLOTHOIDS_BUILD_C_API      "Build the C API (used by Maple)"         OFF)
option(CLOTHOIDS_BUILD_DOCS       "Build the API documentation (Doxygen)"   OFF)
option(CLOTHOIDS_INSTALL          "Generate the install and package rules"  ${PROJECT_IS_TOP_LEVEL})
option(CLOTHOIDS_ENABLE_IPO       "Link time optimization of the library"   OFF)
option(CLOTHOIDS_BUILD_COMPAT     "Build clothoids::compat, the deprecated interface of the original library" ON)

if(PROJECT_IS_TOP_LEVEL)
  set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
  if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  endif()
  # Windows has no rpath: the executables (tests, examples) find the DLLs
  # only in their own directory.
  if(WIN32 AND NOT CMAKE_RUNTIME_OUTPUT_DIRECTORY)
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/bin)
  endif()
endif()

include(GNUInstallDirs)

# Warnings for the targets of this project only (never propagated).
add_library(clothoids_warnings INTERFACE)
if(MSVC)
  target_compile_options(clothoids_warnings INTERFACE /W4)
else()
  target_compile_options(clothoids_warnings INTERFACE
    -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wsign-conversion)
endif()

add_subdirectory(src)

# Library linked into the Python, MATLAB and C API modules: the static one
# when it is built, so that the modules are self-contained.
if(TARGET clothoids_static)
  set(CLOTHOIDS_MODULE_LIBRARY clothoids::clothoids_static)
else()
  set(CLOTHOIDS_MODULE_LIBRARY clothoids::clothoids_shared)
endif()

if(CLOTHOIDS_BUILD_TESTS)
  enable_testing()
  # Catch2 from the git submodule, or an installed one.
  if(EXISTS ${clothoids_SOURCE_DIR}/external/Catch2/CMakeLists.txt)
    add_subdirectory(external/Catch2 EXCLUDE_FROM_ALL SYSTEM)
    list(APPEND CMAKE_MODULE_PATH ${clothoids_SOURCE_DIR}/external/Catch2/extras)
  else()
    find_package(Catch2 3 REQUIRED)
  endif()
  add_subdirectory(tests)
endif()

if(CLOTHOIDS_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()

if(CLOTHOIDS_BUILD_BENCHMARKS)
  add_subdirectory(benchmarks)
endif()

if(CLOTHOIDS_BUILD_PYTHON)
  add_subdirectory(bindings/python)
endif()

if(CLOTHOIDS_BUILD_MATLAB)
  add_subdirectory(bindings/matlab)
endif()

if(CLOTHOIDS_BUILD_C_API OR CLOTHOIDS_BUILD_TESTS)
  add_subdirectory(bindings/c)
  add_subdirectory(bindings/maple)
endif()

if(CLOTHOIDS_BUILD_DOCS)
  add_subdirectory(docs)
endif()

if(CLOTHOIDS_INSTALL)
  include(cmake/install.cmake)
endif()
