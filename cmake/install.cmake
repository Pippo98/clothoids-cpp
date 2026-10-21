include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

install(TARGETS clothoids
  EXPORT clothoidsTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY ${PROJECT_SOURCE_DIR}/include/clothoids
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

install(EXPORT clothoidsTargets
  NAMESPACE clothoids::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/clothoids)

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
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/clothoids)
