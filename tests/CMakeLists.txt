include(Catch)

# The test sources are compiled once and linked with each library variant.
add_library(clothoids_test_objects OBJECT
  test_arcs.cpp
  test_closest_point.cpp
  test_clothoid_curve.cpp
  test_clothoid_list.cpp
  test_dubins.cpp
  test_fresnel.cpp
  test_g1.cpp
  test_g2_hermite.cpp
  test_intersection.cpp
  test_io.cpp
  test_reeds_shepp.cpp
  test_spline_g2.cpp
  test_static_allocation.cpp)
target_include_directories(clothoids_test_objects PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}
  ${clothoids_SOURCE_DIR}/include)
target_compile_features(clothoids_test_objects PRIVATE cxx_std_20)
target_link_libraries(clothoids_test_objects PRIVATE Catch2::Catch2 clothoids_warnings)
set_target_properties(clothoids_test_objects PROPERTIES CXX_EXTENSIONS OFF)

foreach(variant static shared)
  if(TARGET clothoids_${variant})
    add_executable(clothoids_tests_${variant} $<TARGET_OBJECTS:clothoids_test_objects>)
    target_link_libraries(clothoids_tests_${variant} PRIVATE
      clothoids::clothoids_${variant}
      Catch2::Catch2WithMain)
    catch_discover_tests(clothoids_tests_${variant} TEST_SUFFIX " (${variant})")
  endif()
endforeach()

# The private helpers of the library, compiled with their tests.
add_executable(clothoids_internal_tests test_polynomial.cpp ${clothoids_SOURCE_DIR}/src/polynomial.cpp)
target_include_directories(clothoids_internal_tests PRIVATE
  ${clothoids_SOURCE_DIR}/src
  ${clothoids_SOURCE_DIR}/include)
target_compile_features(clothoids_internal_tests PRIVATE cxx_std_20)
target_link_libraries(clothoids_internal_tests PRIVATE Catch2::Catch2WithMain clothoids_warnings)
catch_discover_tests(clothoids_internal_tests TEST_SUFFIX " (internal)")

# The library must build and run without exceptions and RTTI, as on
# embedded targets.
if(NOT MSVC)
  add_executable(clothoids_no_exceptions
    ${clothoids_SOURCE_DIR}/examples/static_storage.cpp
    ${CLOTHOIDS_SOURCES})
  target_include_directories(clothoids_no_exceptions PRIVATE ${clothoids_SOURCE_DIR}/include)
  target_compile_features(clothoids_no_exceptions PRIVATE cxx_std_20)
  target_compile_options(clothoids_no_exceptions PRIVATE -fno-exceptions -fno-rtti)
  target_compile_definitions(clothoids_no_exceptions PRIVATE ${CLOTHOIDS_IO_DEFINITIONS})
  target_link_libraries(clothoids_no_exceptions PRIVATE clothoids_warnings)
  add_test(NAME no_exceptions_no_rtti COMMAND clothoids_no_exceptions)
endif()

# The MATLAB MEX files on an emulation of the C MEX API (no MATLAB needed),
# linked in one program with mexFunction renamed after each file.
set(matlab_dir ${clothoids_SOURCE_DIR}/bindings/matlab)
set(matlab_mex_files ClothoidCurveMexWrapper ClothoidListMexWrapper FresnelCS)
set(matlab_mex_sources)
foreach(mex IN LISTS matlab_mex_files)
  set_source_files_properties(${matlab_dir}/${mex}.cpp PROPERTIES COMPILE_DEFINITIONS mexFunction=${mex})
  list(APPEND matlab_mex_sources ${matlab_dir}/${mex}.cpp)
endforeach()
add_executable(clothoids_mex_emulation ${matlab_mex_sources} ${matlab_dir}/emulation/mex_emulation_test.cpp)
target_include_directories(clothoids_mex_emulation PRIVATE ${matlab_dir}/emulation)
target_link_libraries(clothoids_mex_emulation PRIVATE clothoids::clothoids)
if(MSVC)
  # the emulated mexErrMsgIdAndTxt throws through extern "C" functions
  target_compile_options(clothoids_mex_emulation PRIVATE /EHc-)
endif()
add_test(NAME matlab_gateway_emulated COMMAND clothoids_mex_emulation)

# The deprecated interface of the original library: its tests, without the deprecation warnings, and a check that the
# warnings are there for code that uses it (the check target must fail to build with them as errors).
if(TARGET clothoids_compat)
  add_executable(clothoids_compat_tests test_compat.cpp)
  target_include_directories(clothoids_compat_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(clothoids_compat_tests PRIVATE clothoids::compat Catch2::Catch2WithMain clothoids_warnings)
  if(MSVC)
    target_compile_options(clothoids_compat_tests PRIVATE /wd4996)
  else()
    target_compile_options(clothoids_compat_tests PRIVATE -Wno-deprecated-declarations)
  endif()
  catch_discover_tests(clothoids_compat_tests TEST_SUFFIX " (compat)")

  add_executable(clothoids_compat_deprecation_check EXCLUDE_FROM_ALL compat_deprecation_check.cpp)
  target_link_libraries(clothoids_compat_deprecation_check PRIVATE clothoids::compat)
  if(MSVC)
    target_compile_options(clothoids_compat_deprecation_check PRIVATE /we4996)
  else()
    target_compile_options(clothoids_compat_deprecation_check PRIVATE -Werror=deprecated-declarations)
  endif()
  add_test(NAME compat_deprecation_warnings
    COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target clothoids_compat_deprecation_check
            --config $<CONFIG>)
  set_tests_properties(compat_deprecation_warnings PROPERTIES WILL_FAIL TRUE)
endif()
