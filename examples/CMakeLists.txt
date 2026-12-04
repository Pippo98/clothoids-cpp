foreach(example g2_hermite g1_hermite spline static_storage arcs dubins reeds_shepp tracking collision track files)
  add_executable(example_${example} ${example}.cpp)
  target_link_libraries(example_${example} PRIVATE clothoids::clothoids clothoids_warnings)
endforeach()
