add_library(nexus_navier_stokes STATIC
    src/free_slip_boundary_condition.cpp
    src/navier_transient_system.cpp
    src/stokes_linear_system.cpp
    src/register_navier.cpp
    "${CMAKE_CURRENT_SOURCE_DIR}/src/mfem/navier_solver.cpp")
nexus_configure_library(nexus_navier_stokes)
target_include_directories(nexus_navier_stokes PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nexus_navier_stokes PUBLIC Nexus::Framework)
add_library(Nexus::NavierStokes ALIAS nexus_navier_stokes)
set_property(TARGET nexus_navier_stokes PROPERTY NEXUS_LAYER physical_module)
