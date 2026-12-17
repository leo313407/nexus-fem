add_library(nexus_diffusion STATIC
    src/register_diffusion.cpp)
nexus_configure_library(nexus_diffusion)
target_include_directories(nexus_diffusion PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nexus_diffusion PUBLIC Nexus::Framework)
add_library(Nexus::Diffusion ALIAS nexus_diffusion)
set_property(TARGET nexus_diffusion PROPERTY NEXUS_LAYER physical_module)
