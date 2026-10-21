foreach(example g2_hermite spline static_storage)
  add_executable(example_${example} ${example}.cpp)
  target_link_libraries(example_${example} PRIVATE clothoids::clothoids clothoids_warnings)
endforeach()
