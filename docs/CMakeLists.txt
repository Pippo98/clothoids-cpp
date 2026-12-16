# API documentation of the public headers (C++ and C interface), with README.md as the main page:
#   cmake -S . -B build -DCLOTHOIDS_BUILD_DOCS=ON && cmake --build build --target clothoids_docs
# writes build/docs/html/index.html.
find_package(Doxygen REQUIRED)

set(DOXYGEN_PROJECT_NAME "clothoids")
set(DOXYGEN_PROJECT_NUMBER ${PROJECT_VERSION})
# one line in the sidebar, or it covers the search box
set(DOXYGEN_PROJECT_BRIEF "Clothoid curves, splines and paths")
set(DOXYGEN_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set(DOXYGEN_USE_MDFILE_AS_MAINPAGE ${clothoids_SOURCE_DIR}/README.md)
# anchors of the markdown headings as on GitHub, for the links of README.md
set(DOXYGEN_MARKDOWN_ID_STYLE GITHUB)
# include paths as the users write them: clothoids/clothoid_curve.hpp, clothoids_c.h
set(DOXYGEN_STRIP_FROM_PATH ${clothoids_SOURCE_DIR})
set(DOXYGEN_STRIP_FROM_INC_PATH ${clothoids_SOURCE_DIR}/include ${clothoids_SOURCE_DIR}/bindings/c/include)
set(DOXYGEN_FULL_PATH_NAMES YES)
# members in the order of the headers, grouped by their @name blocks
set(DOXYGEN_SORT_MEMBER_DOCS NO)
set(DOXYGEN_GENERATE_TREEVIEW YES)
set(DOXYGEN_EXTRACT_ALL NO)
set(DOXYGEN_WARN_IF_UNDOCUMENTED YES)
# the export macro of the C interface expands to nothing
set(DOXYGEN_MACRO_EXPANSION YES)
set(DOXYGEN_EXPAND_ONLY_PREDEF YES)
set(DOXYGEN_PREDEFINED CLOTHOIDS_C_API=)

# Doxygen Awesome theme (git submodule), light and dark: the default style of Doxygen without it.
set(_awesome ${clothoids_SOURCE_DIR}/external/doxygen-awesome-css)
if(EXISTS ${_awesome}/doxygen-awesome.css)
  set(DOXYGEN_HTML_EXTRA_STYLESHEET
    ${_awesome}/doxygen-awesome.css
    ${_awesome}/doxygen-awesome-sidebar-only.css
    ${_awesome}/doxygen-awesome-sidebar-only-darkmode-toggle.css)
  set(DOXYGEN_HTML_EXTRA_FILES ${_awesome}/doxygen-awesome-darkmode-toggle.js)
  # settings the theme requires
  set(DOXYGEN_HTML_COLORSTYLE LIGHT)
  set(DOXYGEN_DISABLE_INDEX NO)
  set(DOXYGEN_FULL_SIDEBAR NO)
  # the header of the installed Doxygen, with the button that switches between light and dark
  execute_process(
    COMMAND ${DOXYGEN_EXECUTABLE} -w html header.html footer.html style.css
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    OUTPUT_QUIET
    COMMAND_ERROR_IS_FATAL ANY)
  file(READ ${CMAKE_CURRENT_BINARY_DIR}/header.html _header)
  string(REPLACE "</head>" [[<script type="text/javascript" src="$relpath^doxygen-awesome-darkmode-toggle.js"></script>
<script type="text/javascript">DoxygenAwesomeDarkModeToggle.init()</script>
</head>]] _header "${_header}")
  file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/header_awesome.html "${_header}")
  set(DOXYGEN_HTML_HEADER ${CMAKE_CURRENT_BINARY_DIR}/header_awesome.html)
else()
  message(STATUS "clothoids: external/doxygen-awesome-css is not checked out, the documentation uses the default style")
endif()

# the headers in the order of the topics
doxygen_add_docs(clothoids_docs
  ${clothoids_SOURCE_DIR}/README.md
  ${clothoids_SOURCE_DIR}/CHANGELOG.md
  ${clothoids_SOURCE_DIR}/docs/guide.md
  ${clothoids_SOURCE_DIR}/docs/building.md
  ${clothoids_SOURCE_DIR}/docs/bindings.md
  ${clothoids_SOURCE_DIR}/docs/performance.md
  ${clothoids_SOURCE_DIR}/docs/original_library.md
  ${clothoids_SOURCE_DIR}/include/clothoids/clothoids.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/config.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/fwd.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/types.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/angles.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/fresnel.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/clothoid_curve.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/g1.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/g2_hermite.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/spline_g2.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/arcs.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/dubins.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/reeds_shepp.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/clothoid_list.hpp
  ${clothoids_SOURCE_DIR}/include/clothoids/io.hpp
  ${clothoids_SOURCE_DIR}/bindings/c/include/clothoids_c.h
  COMMENT "Building the API documentation with Doxygen")
