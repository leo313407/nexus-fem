#include "nexus/material/material_runtime.hpp"
#include "nexus/registry/component_registry.hpp"
namespace Nexus {
MaterialDefinition linearThermalConductivityMaterial()
{
    MaterialDefinition material;
    material.id = "thermal-linear-conductivity";
    material.name = "ThermalLinearConductivity";
    material.model = "ThermalLinearConductivity";
    material.phase = "solid";
    material.allowed_phases = {"solid"};
    material.metadata = {
        {"source", "heat_transfer module material template"},
        {"version", "2"}};

    PropertyBinding density{{"mass_density", 1}, {"kg/m3"},
                            {"material_library", "material_library.constant", "1"}};
    density.parameters = {{"value", 1.0}};
    density.parameter_units = {{"value", {"kg/m3"}}};

    PropertyBinding heat_capacity{{"specific_heat_capacity", 1}, {"J/(kg K)"},
                                  {"material_library", "material_library.constant", "1"}};
    heat_capacity.parameters = {{"value", 1.0}};
    heat_capacity.parameter_units = {{"value", {"J/(kg K)"}}};

    PropertyBinding conductivity{{"thermal_conductivity", 1}, {"W/(m K)"},
                                 {"heat_transfer", "heat_transfer.linear_thermal_conductivity", "1"}};
    conductivity.parameters = {
        {"reference_value", 1.0},
        {"reference_temperature", 300.0},
        {"temperature_coefficient", 0.001}};
    conductivity.parameter_units = {
        {"reference_value", {"W/(m K)"}},
        {"reference_temperature", {"K"}},
        {"temperature_coefficient", {"1/K"}}};
    conductivity.preferred_execution = PropertyExecution::HostStaged;
    conductivity.host_staging = HostStagingPoint::AcceptedStep;

    material.properties = {
        {density.key, density},
        {heat_capacity.key, heat_capacity},
        {conductivity.key, conductivity}};
    return material;
}

void registerLinearConductivityExample(ComponentRegistry& registry) {
    registry.materialRuntime()->registerModel("ThermalLinearConductivity",linearThermalConductivityMaterial());
}
}
