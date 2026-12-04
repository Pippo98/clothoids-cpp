# The benchmarks are compiled once and linked with each library variant.
foreach(benchmark lists splines reeds_shepp)
  add_library(clothoids_benchmark_${benchmark}_objects OBJECT benchmark_${benchmark}.cpp)
  target_include_directories(clothoids_benchmark_${benchmark}_objects PRIVATE ${clothoids_SOURCE_DIR}/include ${PROJECT_BINARY_DIR}/include)
  target_compile_features(clothoids_benchmark_${benchmark}_objects PRIVATE cxx_std_20)
  target_link_libraries(clothoids_benchmark_${benchmark}_objects PRIVATE clothoids_warnings)

  foreach(variant static shared)
    if(TARGET clothoids_${variant})
      add_executable(benchmark_${benchmark}_${variant} $<TARGET_OBJECTS:clothoids_benchmark_${benchmark}_objects>)
      target_link_libraries(benchmark_${benchmark}_${variant} PRIVATE clothoids::clothoids_${variant})
    endif()
  endforeach()
endforeach()
