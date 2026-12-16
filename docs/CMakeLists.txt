# API documentation of the public headers (C++ and C interface), with README.md as the main page:
#   cmake -S . -B build -DCLOTHOIDS_BUILD_DOCS=ON && cmake --build build --target clothoids_docs
# writes build/docs/html/index.html.
find_package(Doxygen REQUIRED)

set(DOXYGEN_PROJECT_NAME "clothoids")
set(DOXYGEN_PROJECT_NUMBER ${PROJECT_VERSION})
set(DOXYGEN_PROJECT_BRIEF ${PROJECT_DESCRIPTION})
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

# the headers in the order of the topics
doxygen_add_docs(clothoids_docs
  ${clothoids_SOURCE_DIR}/README.md
  ${clothoids_SOURCE_DIR}/CHANGELOG.md
  ${clothoids_SOURCE_DIR}/docs/GUIDE.md
  ${clothoids_SOURCE_DIR}/docs/BUILDING.md
  ${clothoids_SOURCE_DIR}/docs/BINDINGS.md
  ${clothoids_SOURCE_DIR}/docs/PERFORMANCE.md
  ${clothoids_SOURCE_DIR}/docs/ORIGINAL_LIBRARY.md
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
