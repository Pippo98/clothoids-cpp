find_package(Matlab REQUIRED COMPONENTS MX_LIBRARY OPTIONAL_COMPONENTS MAIN_PROGRAM)

# The toolbox folder, the one to add to the MATLAB path: the MEX files next to the classes that wrap them (and the
# help of FresnelCS, which must be in the same folder as its MEX file).
set(CLOTHOIDS_MATLAB_TOOLBOX_DIR ${CMAKE_CURRENT_BINARY_DIR}/toolbox)
set(CLOTHOIDS_MATLAB_FILES CurveBase.m ClothoidCurve.m ClothoidList.m FresnelCS.m)
# The folders of the MATLAB libraries, kept by the installed MEX files (mexmaca64 -> maca64).
string(REGEX REPLACE "^mex" "" _matlab_arch "${Matlab_MEX_EXTENSION}")
set(_matlab_rpath "${Matlab_ROOT_DIR}/bin/${_matlab_arch};${Matlab_ROOT_DIR}/extern/bin/${_matlab_arch}")

foreach(file IN LISTS CLOTHOIDS_MATLAB_FILES)
  configure_file(${file} ${CLOTHOIDS_MATLAB_TOOLBOX_DIR}/${file} COPYONLY)
endforeach()

set(CLOTHOIDS_MEX_FILES ClothoidCurveMexWrapper ClothoidListMexWrapper FresnelCS)
foreach(mex IN LISTS CLOTHOIDS_MEX_FILES)
  matlab_add_mex(NAME ${mex} SRC ${mex}.cpp LINK_TO ${CLOTHOIDS_MODULE_LIBRARY})
  target_compile_features(${mex} PRIVATE cxx_std_20)
  # the generator expression keeps multi-config generators from adding a subfolder per configuration
  set_target_properties(${mex} PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY ${CLOTHOIDS_MATLAB_TOOLBOX_DIR}$<0:>
    RUNTIME_OUTPUT_DIRECTORY ${CLOTHOIDS_MATLAB_TOOLBOX_DIR}$<0:>
    # installed MEX files keep the paths of the MATLAB libraries they link (else dlopen fails outside the build)
    INSTALL_RPATH "${_matlab_rpath}")
  # On macOS FindMatlab exports the symbols of the C++ MEX API from every MEX
  # file (cppMexFunction.map, made undefined with -Wl,-U), and recent Apple
  # linkers refuse to export undefined symbols. The MEX files use the C MEX
  # API: export the two symbols the mex command exports for it.
  if(APPLE)
    set_target_properties(${mex} PROPERTIES LINK_FLAGS
      "-Wl,-exported_symbols_list,${Matlab_EXTERN_LIBRARY_DIR}/c_exportsmexfileversion.map")
  endif()
endforeach()

# The unit tests run in MATLAB itself, when it is installed (not only its
# libraries, as for the MATLAB Runtime).
if(CLOTHOIDS_BUILD_TESTS AND Matlab_MAIN_PROGRAM)
  add_test(NAME matlab_bindings
    COMMAND ${Matlab_MAIN_PROGRAM} -batch
      "addpath('${CLOTHOIDS_MATLAB_TOOLBOX_DIR}', '${CMAKE_CURRENT_SOURCE_DIR}/tests'); results = runtests('test_clothoids'); disp(table(results)); assert(all([results.Passed]))")
endif()

if(CLOTHOIDS_INSTALL)
  install(TARGETS ${CLOTHOIDS_MEX_FILES}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}/matlab COMPONENT matlab
    RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}/matlab COMPONENT matlab)
  install(FILES ${CLOTHOIDS_MATLAB_FILES} clothoids_example.m
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/matlab
    COMPONENT matlab)
endif()
