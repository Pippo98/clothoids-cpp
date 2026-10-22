find_package(Matlab REQUIRED COMPONENTS MX_LIBRARY OPTIONAL_COMPONENTS MAIN_PROGRAM)

matlab_add_mex(NAME clothoids_mex SRC clothoids_mex.cpp LINK_TO ${CLOTHOIDS_MODULE_LIBRARY})
target_compile_features(clothoids_mex PRIVATE cxx_std_20)

# On macOS FindMatlab exports the symbols of the C++ MEX API from every MEX
# file (cppMexFunction.map, made undefined with -Wl,-U), and recent Apple
# linkers refuse to export undefined symbols. The gateway uses the C MEX API:
# export the two symbols the mex command exports for it.
if(APPLE)
  set_target_properties(clothoids_mex PROPERTIES LINK_FLAGS
    "-Wl,-exported_symbols_list,${Matlab_EXTERN_LIBRARY_DIR}/c_exportsmexfileversion.map")
endif()

# The unit tests run in MATLAB itself, when it is installed (not only its
# libraries, as for the MATLAB Runtime).
if(CLOTHOIDS_BUILD_TESTS AND Matlab_MAIN_PROGRAM)
  add_test(NAME matlab_bindings
    COMMAND ${Matlab_MAIN_PROGRAM} -batch
      "addpath('$<TARGET_FILE_DIR:clothoids_mex>', '${CMAKE_CURRENT_SOURCE_DIR}/tests'); results = runtests('test_clothoids_mex'); disp(table(results)); assert(all([results.Passed]))")
endif()

if(CLOTHOIDS_INSTALL)
  install(TARGETS clothoids_mex
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/matlab
    COMPONENT matlab)
  install(FILES clothoids_example.m
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/matlab
    COMPONENT matlab)
endif()
