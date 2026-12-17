#include "nexus/materiallibrary/materials/uo2/uo2_material.hpp"
namespace Nexus::MaterialLibrary {
MaterialDefinition uo2Material()
{
    MaterialDefinition material;
    material.id = "uo2-example"; material.name = "UO2Example"; material.model = "UO2Example";
    material.phase = "solid"; material.allowed_phases = {"solid"};
    material.metadata = {{"source", "illustrative SI material data"}, {"version", "2"}};
    PropertyBinding density{{"mass_density", 1}, {"kg/m3"}, {"material_library", "material_library.constant", "1"}};
    density.parameters = {{"value", 10970.0}}; density.parameter_units = {{"value", {"kg/m3"}}};
    PropertyBinding cp{{"specific_heat_capacity", 1}, {"J/(kg K)"}, {"material_library", "material_library.quadratic", "1"}};
    cp.parameters = {{"a0", 330.0}, {"a1", 0.20}, {"a2", 1.0e-4}, {"reference_temperature", 900.0}};
    cp.parameter_units = {{"a0", {"J/(kg K)"}}, {"a1", {"J/(kg K)"}}, {"a2", {"J/(kg K)"}}, {"reference_temperature", {"K"}}};
    cp.preferred_execution = PropertyExecution::HostStaged; cp.host_staging = HostStagingPoint::AcceptedStep;
    PropertyBinding conductivity{{"thermal_conductivity", 1}, {"W/(m K)"}, {"material_library", "material_library.table_2d", "1"}};
    conductivity.string_parameters = {
        {"file", "materiallibrary/materials/uo2/thermal_conductivity.csv"},
        {"table_type", "long"}, {"pressure_column", "p"}, {"temperature_column", "T"},
        {"value_column", "k"}, {"extrapolation", "error"}};
    conductivity.preferred_execution = PropertyExecution::DeviceNative;
    material.properties = {{density.key, density}, {cp.key, cp}, {conductivity.key, conductivity}};
    return material;
}
}
