add_library(nexus_material_library STATIC
    src/providers/constant_provider.cpp
    src/providers/analytic_provider.cpp
    src/providers/table_provider.cpp
    src/providers/provider_registry.cpp
    src/providers/staged_constant_provider.cpp
    src/providers/linear_temperature_provider.cpp
    src/providers/table_reader/long_table_reader.cpp
    src/providers/table_reader/grid_table_reader.cpp
    src/providers/table_reader/yaml_table_reader.cpp
    src/materials/uo2/uo2_material.cpp
    src/materials/material_models.cpp
    src/registration.cpp)
nexus_configure_library(nexus_material_library)
target_include_directories(nexus_material_library PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nexus_material_library PUBLIC Nexus::Framework)
target_compile_definitions(nexus_material_library PRIVATE NEXUS_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
add_library(Nexus::MaterialLibrary ALIAS nexus_material_library)
set_property(TARGET nexus_material_library PROPERTY NEXUS_LAYER material_library)
