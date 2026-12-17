add_library(nexus_porous_flow STATIC
    src/coupled_darcy.cpp
    src/LinearResistance.cpp
    src/register_block.cpp)
nexus_configure_library(nexus_porous_flow)
target_include_directories(nexus_porous_flow PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nexus_porous_flow PUBLIC Nexus::Framework)
add_library(Nexus::PorousFlow ALIAS nexus_porous_flow)
set_property(TARGET nexus_porous_flow PROPERTY NEXUS_LAYER physical_module)
