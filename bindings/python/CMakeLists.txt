find_package(Python 3.8 REQUIRED COMPONENTS Interpreter Development.Module)

# pybind11 from the git submodule, or an installed one (for instance the one
# pip installs as a build requirement, see pyproject.toml).
if(EXISTS ${clothoids_SOURCE_DIR}/external/pybind11/CMakeLists.txt)
  add_subdirectory(${clothoids_SOURCE_DIR}/external/pybind11
                   ${clothoids_BINARY_DIR}/external/pybind11 EXCLUDE_FROM_ALL SYSTEM)
else()
  execute_process(COMMAND ${Python_EXECUTABLE} -m pybind11 --cmakedir
    OUTPUT_VARIABLE _pybind11_cmake_dir
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
  find_package(pybind11 CONFIG REQUIRED HINTS ${_pybind11_cmake_dir})
endif()

pybind11_add_module(clothoids_python clothoids_python.cpp)
set_target_properties(clothoids_python PROPERTIES OUTPUT_NAME clothoids)
target_link_libraries(clothoids_python PRIVATE ${CLOTHOIDS_MODULE_LIBRARY})
target_compile_definitions(clothoids_python PRIVATE CLOTHOIDS_VERSION="${PROJECT_VERSION}")

if(CLOTHOIDS_BUILD_TESTS)
  add_test(NAME python_bindings
    COMMAND ${Python_EXECUTABLE} -m unittest discover -s ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  set_tests_properties(python_bindings PROPERTIES
    ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:clothoids_python>")
endif()

if(CLOTHOIDS_INSTALL)
  # Relative to CMAKE_INSTALL_PREFIX; pip (pyproject.toml) sets it to ".", the
  # root of the wheel. A STRING, not a PATH: CMake would make a relative PATH
  # given on the command line absolute.
  set(CLOTHOIDS_PYTHON_INSTALL_DIR
    "${CMAKE_INSTALL_LIBDIR}/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages"
    CACHE STRING "Install directory of the Python module")
  install(TARGETS clothoids_python
    LIBRARY DESTINATION ${CLOTHOIDS_PYTHON_INSTALL_DIR} COMPONENT python
    RUNTIME DESTINATION ${CLOTHOIDS_PYTHON_INSTALL_DIR} COMPONENT python)
endif()
