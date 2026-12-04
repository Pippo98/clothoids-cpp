set(CLOTHOIDS_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/angles.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/arcs.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/clothoid_curve.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/clothoid_list.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/dubins.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/dubins3p.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/fresnel.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/g1.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/g2_hermite.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/intersection.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/io.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/linear_algebra.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/polynomial.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/projection.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/reeds_shepp.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/spline_g2.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/types.cpp)
# also used by the test that builds the library without exceptions
set(CLOTHOIDS_SOURCES ${CLOTHOIDS_SOURCES} PARENT_SCOPE)

# io.cpp writes and reads the numbers with std::to_chars and std::from_chars
# when the standard library has them for double (libc++ only since LLVM 20,
# and on macOS only for recent deployment targets), else with string streams.
include(CheckCXXSourceCompiles)
block()
  set(CMAKE_CXX_STANDARD 20)
  check_cxx_source_compiles([=[
    #include <charconv>
    int main() {
      char s[32];
      double v = 0.5;
      const std::to_chars_result w = std::to_chars(s, s + 32, v);
      const std::from_chars_result r = std::from_chars(s, w.ptr, v);
      return r.ptr == w.ptr ? 0 : 1;
    }]=] CLOTHOIDS_HAVE_FLOAT_CHARCONV)
endblock()
if(CLOTHOIDS_HAVE_FLOAT_CHARCONV)
  set(CLOTHOIDS_IO_DEFINITIONS CLOTHOIDS_HAVE_FLOAT_CHARCONV=1)
else()
  set(CLOTHOIDS_IO_DEFINITIONS CLOTHOIDS_HAVE_FLOAT_CHARCONV=0)
endif()
set(CLOTHOIDS_IO_DEFINITIONS ${CLOTHOIDS_IO_DEFINITIONS} PARENT_SCOPE)

# The sources are compiled once, as position independent code, and the same
# object files make the static and the shared library.
add_library(clothoids_objects OBJECT ${CLOTHOIDS_SOURCES})
target_include_directories(clothoids_objects PUBLIC ${clothoids_SOURCE_DIR}/include)
target_compile_features(clothoids_objects PUBLIC cxx_std_20)
target_link_libraries(clothoids_objects PRIVATE clothoids_warnings)
target_compile_definitions(clothoids_objects PRIVATE ${CLOTHOIDS_IO_DEFINITIONS})
set_target_properties(clothoids_objects PROPERTIES
  CXX_EXTENSIONS OFF
  POSITION_INDEPENDENT_CODE ON)

# The functions that cost about as much as a call are inline in the headers.
# Link time optimization also inlines across the sources of the library and
# into the code that calls it (e.g. the Fresnel integrals of
# ClothoidCurve::eval), but the static library then contains compiler specific
# intermediate code: its users must link with the same compiler and link time
# optimization enabled.
if(CLOTHOIDS_ENABLE_IPO)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT _ipo_supported OUTPUT _ipo_error)
  if(NOT _ipo_supported)
    message(FATAL_ERROR "CLOTHOIDS_ENABLE_IPO: ${_ipo_error}")
  endif()
  set_target_properties(clothoids_objects PROPERTIES INTERPROCEDURAL_OPTIMIZATION ON)
endif()

function(clothoids_library target type)
  add_library(${target} ${type} $<TARGET_OBJECTS:clothoids_objects>)
  add_library(clothoids::${target} ALIAS ${target})
  target_include_directories(${target} PUBLIC
    $<BUILD_INTERFACE:${clothoids_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
  target_compile_features(${target} PUBLIC cxx_std_20)
  set_target_properties(${target} PROPERTIES EXPORT_NAME ${target})
endfunction()

if(CLOTHOIDS_BUILD_STATIC)
  clothoids_library(clothoids_static STATIC)
  # libclothoids.a; on Windows clothoids_static.lib, not to clash with the
  # import library of the DLL
  if(NOT WIN32)
    set_target_properties(clothoids_static PROPERTIES OUTPUT_NAME clothoids)
  endif()
endif()

if(CLOTHOIDS_BUILD_SHARED)
  clothoids_library(clothoids_shared SHARED)
  set_target_properties(clothoids_shared PROPERTIES
    OUTPUT_NAME clothoids
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    WINDOWS_EXPORT_ALL_SYMBOLS ON)
endif()

if(NOT CLOTHOIDS_BUILD_STATIC AND NOT CLOTHOIDS_BUILD_SHARED)
  message(FATAL_ERROR "Enable CLOTHOIDS_BUILD_STATIC or CLOTHOIDS_BUILD_SHARED")
endif()

# clothoids::clothoids is the shared library when BUILD_SHARED_LIBS is set (or
# only that one is built), the static one otherwise.
if(TARGET clothoids_shared AND (BUILD_SHARED_LIBS OR NOT TARGET clothoids_static))
  add_library(clothoids::clothoids ALIAS clothoids_shared)
else()
  add_library(clothoids::clothoids ALIAS clothoids_static)
endif()

# The deprecated interface of the original library (namespace clothoids::compat), a library of its own on top of
# clothoids::clothoids, so that the core library stays as it is.
if(CLOTHOIDS_BUILD_COMPAT)
  add_library(clothoids_compat ${CMAKE_CURRENT_SOURCE_DIR}/compat.cpp)
  add_library(clothoids::compat ALIAS clothoids_compat)
  target_link_libraries(clothoids_compat PUBLIC clothoids::clothoids PRIVATE $<BUILD_INTERFACE:clothoids_warnings>)
  target_compile_features(clothoids_compat PUBLIC cxx_std_20)
  set_target_properties(clothoids_compat PROPERTIES
    CXX_EXTENSIONS OFF
    POSITION_INDEPENDENT_CODE ON
    EXPORT_NAME compat
    WINDOWS_EXPORT_ALL_SYMBOLS ON)
endif()
