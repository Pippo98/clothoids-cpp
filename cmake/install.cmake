include(CMakePackageConfigHelpers)

set(_clothoids_targets)
foreach(_t clothoids_static clothoids_shared)
  if(TARGET ${_t})
    list(APPEND _clothoids_targets ${_t})
  endif()
endforeach()

# Everything below is the "development" install component; the bindings
# install their files in the components "python", "c_api", "maple" and "matlab"
# (cmake --install build --component python).
install(TARGETS ${_clothoids_targets}
  EXPORT clothoidsTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT development
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT development
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT development)
install(DIRECTORY ${clothoids_SOURCE_DIR}/include/clothoids
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  COMPONENT development)
install(FILES ${PROJECT_BINARY_DIR}/include/clothoids/version.hpp
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/clothoids
  COMPONENT development)

install(EXPORT clothoidsTargets
  NAMESPACE clothoids::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/clothoids
  COMPONENT development)

configure_package_config_file(
  ${CMAKE_CURRENT_LIST_DIR}/clothoidsConfig.cmake.in
  ${PROJECT_BINARY_DIR}/clothoidsConfig.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/clothoids)
write_basic_package_version_file(
  ${PROJECT_BINARY_DIR}/clothoidsConfigVersion.cmake
  COMPATIBILITY SameMajorVersion)
install(FILES
  ${PROJECT_BINARY_DIR}/clothoidsConfig.cmake
  ${PROJECT_BINARY_DIR}/clothoidsConfigVersion.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/clothoids
  COMPONENT development)
