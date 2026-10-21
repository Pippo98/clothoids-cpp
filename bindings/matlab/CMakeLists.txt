find_package(Matlab REQUIRED COMPONENTS MX_LIBRARY)

matlab_add_mex(NAME clothoids_mex SRC clothoids_mex.cpp LINK_TO ${CLOTHOIDS_MODULE_LIBRARY})
target_compile_features(clothoids_mex PRIVATE cxx_std_20)

if(CLOTHOIDS_INSTALL)
  install(TARGETS clothoids_mex
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/matlab
    COMPONENT matlab)
  install(FILES clothoids_example.m
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/matlab
    COMPONENT matlab)
endif()
