include(CMakePackageConfigHelpers)
set(NEXUS_SDK_CUDA "${MFEM_USE_CUDA}")
configure_package_config_file("${CMAKE_CURRENT_LIST_DIR}/NexusConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/NexusConfig.cmake"
    INSTALL_DESTINATION lib/cmake/Nexus)
install(TARGETS nexus_framework ARCHIVE DESTINATION lib)
install(DIRECTORY "${PROJECT_SOURCE_DIR}/framework/include/" DESTINATION include)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/NexusConfig.cmake" DESTINATION lib/cmake/Nexus)
install(FILES "${PROJECT_SOURCE_DIR}/apps/nexus/main.cpp" DESTINATION share/nexus)
