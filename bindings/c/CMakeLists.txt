# Shared library with the C interface (clothoids_c.h), self-contained: it
# embeds the static library when that is built. The Maple interface loads it.
add_library(clothoids_c SHARED clothoids_c.cpp)
add_library(clothoids::clothoids_c ALIAS clothoids_c)
target_include_directories(clothoids_c PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_definitions(clothoids_c PRIVATE CLOTHOIDS_C_BUILDING)
target_compile_features(clothoids_c PRIVATE cxx_std_20)
target_link_libraries(clothoids_c PRIVATE ${CLOTHOIDS_MODULE_LIBRARY} clothoids_warnings)
set_target_properties(clothoids_c PROPERTIES
  CXX_EXTENSIONS OFF
  CXX_VISIBILITY_PRESET hidden
  VERSION ${PROJECT_VERSION}
  SOVERSION ${PROJECT_VERSION_MAJOR})
# export the C functions only, not the C++ symbols of the embedded library
if(APPLE)
  target_link_options(clothoids_c PRIVATE "LINKER:-exported_symbol,_clothoids_*")
elseif(UNIX)
  target_link_options(clothoids_c PRIVATE
    "LINKER:--version-script=${CMAKE_CURRENT_SOURCE_DIR}/clothoids_c.map")
endif()

if(CLOTHOIDS_INSTALL AND CLOTHOIDS_BUILD_C_API)
  install(TARGETS clothoids_c
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT c_api
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT c_api
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT c_api)
  install(FILES include/clothoids_c.h
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    COMPONENT c_api)
  install(FILES
    ${clothoids_SOURCE_DIR}/bindings/maple/Clothoids.mpl
    ${clothoids_SOURCE_DIR}/bindings/maple/example.mpl
    DESTINATION ${CMAKE_INSTALL_DATADIR}/clothoids/maple
    COMPONENT c_api)
endif()

# Load the library at run time and call it through plain function pointers,
# as Maple's define_external does; the header is compiled as C11.
if(CLOTHOIDS_BUILD_TESTS AND NOT WIN32)
  enable_language(C)
  add_executable(clothoids_c_dlopen tests/test_clothoids_c.c)
  target_include_directories(clothoids_c_dlopen PRIVATE include)
  target_link_libraries(clothoids_c_dlopen PRIVATE ${CMAKE_DL_LIBS})
  set_target_properties(clothoids_c_dlopen PROPERTIES C_STANDARD 11 C_EXTENSIONS OFF)
  if(NOT MSVC)
    target_compile_options(clothoids_c_dlopen PRIVATE -Wall -Wextra -Wpedantic)
  endif()
  add_dependencies(clothoids_c_dlopen clothoids_c)
  add_test(NAME c_api_dlopen COMMAND clothoids_c_dlopen $<TARGET_FILE:clothoids_c>)
endif()

# The Maple package, in command-line Maple when it is installed. The paths go through the environment: the maple
# launcher script drops the quotes of the -c arguments.
if(CLOTHOIDS_BUILD_TESTS)
  file(GLOB _clothoids_maple_dirs LIST_DIRECTORIES true
    "/Applications/Maple *" "/opt/maple*/bin" "C:/Program Files/Maple */bin.*")
  find_program(CLOTHOIDS_MAPLE_EXECUTABLE NAMES maple cmaple PATHS ${_clothoids_maple_dirs}
    DOC "Command-line Maple, to test the Maple package")
  if(CLOTHOIDS_MAPLE_EXECUTABLE)
    add_test(NAME maple_bindings
      COMMAND ${CLOTHOIDS_MAPLE_EXECUTABLE} -q ${clothoids_SOURCE_DIR}/bindings/maple/tests/test_clothoids.mpl)
    set_tests_properties(maple_bindings PROPERTIES ENVIRONMENT
      "CLOTHOIDS_MAPLE_PACKAGE=${clothoids_SOURCE_DIR}/bindings/maple/Clothoids.mpl;CLOTHOIDS_C_LIBRARY=$<TARGET_FILE:clothoids_c>")
  endif()
endif()
