add_library(clothoids
  clothoid_curve.cpp
  clothoid_list.cpp
  fresnel.cpp
  g1.cpp
  g2_hermite.cpp
  linear_algebra.cpp
  spline_g2.cpp)
add_library(clothoids::clothoids ALIAS clothoids)

target_include_directories(clothoids PUBLIC
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_features(clothoids PUBLIC cxx_std_20)
set_target_properties(clothoids PROPERTIES CXX_EXTENSIONS OFF)
target_link_libraries(clothoids PRIVATE $<BUILD_INTERFACE:clothoids_warnings>)

# The Python and MATLAB modules are shared objects that link the library.
if(CLOTHOIDS_BUILD_PYTHON OR CLOTHOIDS_BUILD_MATLAB)
  set_target_properties(clothoids PROPERTIES POSITION_INDEPENDENT_CODE ON)
endif()

set_target_properties(clothoids PROPERTIES
  VERSION ${PROJECT_VERSION}
  SOVERSION ${PROJECT_VERSION_MAJOR}
  EXPORT_NAME clothoids)
