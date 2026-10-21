# The benchmark is compiled once and linked with each library variant.
add_library(clothoids_benchmark_objects OBJECT benchmark_lists.cpp)
target_include_directories(clothoids_benchmark_objects PRIVATE ${clothoids_SOURCE_DIR}/include)
target_compile_features(clothoids_benchmark_objects PRIVATE cxx_std_20)
target_link_libraries(clothoids_benchmark_objects PRIVATE clothoids_warnings)

foreach(variant static shared)
  if(TARGET clothoids_${variant})
    add_executable(benchmark_lists_${variant} $<TARGET_OBJECTS:clothoids_benchmark_objects>)
    target_link_libraries(benchmark_lists_${variant} PRIVATE clothoids::clothoids_${variant})
  endif()
endforeach()
