add_library(nexus_neutronics STATIC
    src/ExponentialCrossSection.cpp
    src/ExponentialDiffusivity.cpp
    src/FissionHeat.cpp
    src/fission_heat_term.cpp
    src/frozen_formulas.cpp
    src/multigroup_cross_sections.cpp
    src/multigroup_data.cpp
    src/multigroup_observations.cpp
    src/neutron_boundary.cpp
    src/precursor_terms.cpp
    src/multigroup_terms.cpp
    src/two_group_cross_sections.cpp
    src/two_group_data.cpp
    src/two_group_observations.cpp
    src/two_group_terms.cpp
    src/register_neutronics.cpp)
nexus_configure_library(nexus_neutronics)
target_include_directories(nexus_neutronics PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nexus_neutronics PUBLIC Nexus::Framework)
add_library(Nexus::Neutronics ALIAS nexus_neutronics)
set_property(TARGET nexus_neutronics PROPERTY NEXUS_LAYER physical_module)
