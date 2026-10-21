add_executable(clothoids_tests
  test_clothoid_curve.cpp
  test_clothoid_list.cpp
  test_fresnel.cpp
  test_g1.cpp
  test_g2_hermite.cpp
  test_spline_g2.cpp
  test_static_allocation.cpp)
target_include_directories(clothoids_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(clothoids_tests PRIVATE
  clothoids::clothoids
  Catch2::Catch2WithMain
  clothoids_warnings)
set_target_properties(clothoids_tests PROPERTIES CXX_EXTENSIONS OFF)

include(Catch)
catch_discover_tests(clothoids_tests)
