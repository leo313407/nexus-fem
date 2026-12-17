add_library(nexus_heat_transfer STATIC
    src/advective_heat.cpp
    src/thermal_boundary_marker.cpp
    src/thermal_conduction.cpp
    src/material/linear_thermal_conductivity_material.cpp
    src/material/constant_conductivity.cpp
    src/thermal_transport_resources.cpp
    src/thermal_transport_terms.cpp
    src/thermal_transport_observations.cpp
    src/register_thermal_transport.cpp
    src/register_heat_transfer.cpp)
nexus_configure_library(nexus_heat_transfer)
target_include_directories(nexus_heat_transfer PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nexus_heat_transfer PUBLIC Nexus::Framework)
add_library(Nexus::HeatTransfer ALIAS nexus_heat_transfer)
target_link_libraries(nexus_heat_transfer PUBLIC Nexus::MaterialLibrary)
set_property(TARGET nexus_heat_transfer PROPERTY NEXUS_LAYER physical_module)
