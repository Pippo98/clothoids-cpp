find_package(Python 3.8 REQUIRED COMPONENTS Interpreter Development.Module)

# pybind11 from the git submodule, or an installed one.
if(EXISTS ${clothoids_SOURCE_DIR}/external/pybind11/CMakeLists.txt)
  add_subdirectory(${clothoids_SOURCE_DIR}/external/pybind11
                   ${clothoids_BINARY_DIR}/external/pybind11 EXCLUDE_FROM_ALL SYSTEM)
else()
  find_package(pybind11 CONFIG REQUIRED)
endif()

pybind11_add_module(clothoids_python clothoids_python.cpp)
set_target_properties(clothoids_python PROPERTIES OUTPUT_NAME clothoids)
target_link_libraries(clothoids_python PRIVATE ${CLOTHOIDS_MODULE_LIBRARY})

if(CLOTHOIDS_BUILD_TESTS)
  add_test(NAME python_bindings
    COMMAND ${Python_EXECUTABLE} -m unittest discover -s ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  set_tests_properties(python_bindings PROPERTIES
    ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:clothoids_python>")
endif()

if(CLOTHOIDS_INSTALL)
  set(CLOTHOIDS_PYTHON_INSTALL_DIR
    "${CMAKE_INSTALL_LIBDIR}/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages"
    CACHE PATH "Install directory of the Python module")
  install(TARGETS clothoids_python LIBRARY DESTINATION ${CLOTHOIDS_PYTHON_INSTALL_DIR})
endif()
