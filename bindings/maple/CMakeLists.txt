# Maple package on the C interface (bindings/c), as a Maple toolbox folder:
#   <build>/bindings/maple/toolbox/Clothoids/
#     Clothoids.mpl, example.mpl            the source of the package, an example
#     lib/Clothoids.mla                     the package saved to an archive (when command-line Maple is found)
#     lib/Clothoids.help                    its help pages, from help/*.txt (idem)
#     lib/libclothoids_c.<ext>              the C library, found by the archive
# Copied to ~/maple/toolbox (or installed there, see CLOTHOIDS_MAPLE_TOOLBOX_DIR), it is loaded by with(Clothoids).
# -DCLOTHOIDS_MAPLE_EXECUTABLE=OFF skips the archive.
file(GLOB _clothoids_maple_dirs LIST_DIRECTORIES true
  "/Applications/Maple *" "/opt/maple*/bin" "C:/Program Files/Maple */bin.*")
find_program(CLOTHOIDS_MAPLE_EXECUTABLE NAMES maple cmaple PATHS ${_clothoids_maple_dirs}
  DOC "Command-line Maple, to save the Maple package to an archive and to test it")
set(CLOTHOIDS_MAPLE_TOOLBOX_DIR "${CMAKE_INSTALL_DATADIR}/clothoids/maple/toolbox" CACHE STRING
  "Folder where cmake --install puts the Maple toolbox Clothoids: relative to the prefix, or absolute (e.g. $HOME/maple/toolbox)")

set(CLOTHOIDS_MAPLE_TOOLBOX ${CMAKE_CURRENT_BINARY_DIR}/toolbox/Clothoids)
foreach(file Clothoids.mpl example.mpl)
  configure_file(${file} ${CLOTHOIDS_MAPLE_TOOLBOX}/${file} COPYONLY)
endforeach()

set(_library ${CLOTHOIDS_MAPLE_TOOLBOX}/lib/${CMAKE_SHARED_LIBRARY_PREFIX}clothoids_c${CMAKE_SHARED_LIBRARY_SUFFIX})
add_custom_command(OUTPUT ${_library}
  COMMAND ${CMAKE_COMMAND} -E make_directory ${CLOTHOIDS_MAPLE_TOOLBOX}/lib
  COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:clothoids_c> ${_library}
  DEPENDS clothoids_c
  VERBATIM)
set(_toolbox_lib_files ${_library})

# The paths go through the environment: the maple launcher script drops the quotes of the -c arguments.
if(CLOTHOIDS_MAPLE_EXECUTABLE AND EXISTS "${CLOTHOIDS_MAPLE_EXECUTABLE}")
  set(_archive ${CLOTHOIDS_MAPLE_TOOLBOX}/lib/Clothoids.mla)
  add_custom_command(OUTPUT ${_archive}
    COMMAND ${CMAKE_COMMAND} -E make_directory ${CLOTHOIDS_MAPLE_TOOLBOX}/lib
    COMMAND ${CMAKE_COMMAND} -E env
      CLOTHOIDS_MAPLE_PACKAGE=${CMAKE_CURRENT_SOURCE_DIR}/Clothoids.mpl
      CLOTHOIDS_MAPLE_ARCHIVE=${_archive}
      ${CLOTHOIDS_MAPLE_EXECUTABLE} -q ${CMAKE_CURRENT_SOURCE_DIR}/save_archive.mpl
    DEPENDS Clothoids.mpl save_archive.mpl
    COMMENT "Saving the Maple package Clothoids to its archive"
    VERBATIM)
  file(GLOB _help_pages CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/help/*.txt)
  set(_help ${CLOTHOIDS_MAPLE_TOOLBOX}/lib/Clothoids.help)
  add_custom_command(OUTPUT ${_help}
    COMMAND ${CMAKE_COMMAND} -E make_directory ${CLOTHOIDS_MAPLE_TOOLBOX}/lib
    COMMAND ${CMAKE_COMMAND} -E env
      CLOTHOIDS_MAPLE_HELP_SOURCE=${CMAKE_CURRENT_SOURCE_DIR}/help
      CLOTHOIDS_MAPLE_HELP_DATABASE=${_help}
      ${CLOTHOIDS_MAPLE_EXECUTABLE} -q ${CMAKE_CURRENT_SOURCE_DIR}/make_help.mpl
    DEPENDS make_help.mpl ${_help_pages}
    COMMENT "Building the help pages of the Maple package Clothoids"
    VERBATIM)
  list(APPEND _toolbox_lib_files ${_archive} ${_help})
else()
  message(STATUS "Command-line Maple not found: the Maple package is not saved to an archive")
endif()
add_custom_target(clothoids_maple ALL DEPENDS ${_toolbox_lib_files})

if(CLOTHOIDS_INSTALL AND CLOTHOIDS_BUILD_C_API)
  install(FILES Clothoids.mpl example.mpl DESTINATION ${CLOTHOIDS_MAPLE_TOOLBOX_DIR}/Clothoids COMPONENT maple)
  install(FILES ${_toolbox_lib_files} DESTINATION ${CLOTHOIDS_MAPLE_TOOLBOX_DIR}/Clothoids/lib COMPONENT maple)
endif()

if(CLOTHOIDS_BUILD_TESTS AND _archive)
  # the toolbox of the build, loaded by with(Clothoids), which finds the library by itself
  add_test(NAME maple_toolbox
    COMMAND ${CLOTHOIDS_MAPLE_EXECUTABLE} -q -b ${CLOTHOIDS_MAPLE_TOOLBOX}/lib -B
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_clothoids.mpl)
  set_tests_properties(maple_toolbox PROPERTIES ENVIRONMENT
    "CLOTHOIDS_MAPLE_HELP_SOURCE=${CMAKE_CURRENT_SOURCE_DIR}/help")
  # the source of the package, with the path of the library
  add_test(NAME maple_source
    COMMAND ${CLOTHOIDS_MAPLE_EXECUTABLE} -q ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_clothoids.mpl)
  set_tests_properties(maple_source PROPERTIES ENVIRONMENT
    "CLOTHOIDS_MAPLE_PACKAGE=${CMAKE_CURRENT_SOURCE_DIR}/Clothoids.mpl;CLOTHOIDS_C_LIBRARY=$<TARGET_FILE:clothoids_c>;CLOTHOIDS_MAPLE_HELP_SOURCE=${CMAKE_CURRENT_SOURCE_DIR}/help")
endif()
