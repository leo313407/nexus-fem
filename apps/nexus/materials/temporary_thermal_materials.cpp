#include "nexus/Components.hpp"
#include "ExampleHeatCapacity.hpp"
#include "ExampleConductivity.hpp"
#include "ExampleHeatSource.hpp"

#include "nexus/material/material_runtime.hpp"
#include "nexus/material/property_provider.hpp"
#include "nexus/registry/component_registry.hpp"

#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>

namespace Nexus::HeatTransfer::Material {
namespace {

PropertyBinding constant(PropertyKey key, const char* unit, double value)
{
    PropertyBinding binding{key, {unit}, {"material_library", "material_library.constant", "1"}};
    binding.parameters = {{"value", value}};
    binding.parameter_units = {{"value", {unit}}};
    return binding;
}

PropertyBinding temperatureProperty(PropertyKey key, const char* unit,
                                    const char* provider, int formula_id)
{
    PropertyBinding binding{key, {unit}, {"heat_transfer", provider, "1"}};
    binding.parameters = {{"formula", static_cast<double>(formula_id)}};
    binding.parameter_units = {{"formula", {"1"}}};
    binding.preferred_execution = PropertyExecution::DeviceNative;
    // binding.preferred_execution = PropertyExecution::HostStaged;
    // binding.host_staging = HostStagingPoint::AcceptedStep;
    return binding;
}

MaterialDefinition makeMaterial(const char* id, const char* name, int formula_id,
                                double density, bool temperature_dependent_capacity)
{
    MaterialDefinition material;
    material.id = id;
    material.name = name;
    material.model = name;
    material.phase = "solid";
    material.allowed_phases = {"solid"};
    material.metadata = {
        {"source", "temporary heat-transfer validation material set"},
        {"version", "1"}};

    auto rho = constant({"mass_density", 1}, "kg/m3", density);
    PropertyBinding cp = temperature_dependent_capacity
        ? temperatureProperty({"specific_heat_capacity", 1}, "J/(kg K)",
                               "heat_transfer.temporary_specific_heat_capacity", formula_id)
        : constant({"specific_heat_capacity", 1}, "J/(kg K)",
                   formula_id == 3 ? 4200.0 : 5000.0);
    auto k = (formula_id == 1 || formula_id == 2)
        ? temperatureProperty({"thermal_conductivity", 1}, "W/(m K)",
                               "heat_transfer.temporary_thermal_conductivity", formula_id)
        : constant({"thermal_conductivity", 1}, "W/(m K)", 0.6);
    auto source = temperatureProperty({"thermal_source", 1}, "W/m2",
                                      "heat_transfer.temporary_thermal_source", formula_id);
    material.properties = {{rho.key, rho}, {cp.key, cp}, {k.key, k}, {source.key, source}};
    return material;
}

} // namespace

void registerTemporaryThermalMaterials(Nexus::ComponentRegistry& registry)
{
    auto* runtime = registry.materialRuntime();
    if (!runtime) throw std::runtime_error("temporary thermal material registration requires material runtime");

    Components objects(registry);
    objects.material<ApplicationMaterials::ExampleHeatCapacity>("heat_transfer.temporary_specific_heat_capacity");
    objects.material<ApplicationMaterials::ExampleConductivity>("heat_transfer.temporary_thermal_conductivity");
    objects.material<ApplicationMaterials::ExampleHeatSource>("heat_transfer.temporary_thermal_source");

    runtime->registerModel("TemporaryHotRod", makeMaterial(
        "temporary-hot-rod", "TemporaryHotRod", 1, 10410.0, true));
    runtime->registerModel("TemporaryWhiteRod", makeMaterial(
        "temporary-white-rod", "TemporaryWhiteRod", 2, 8000.0, true));
    runtime->registerModel("TemporaryColdRod", makeMaterial(
        "temporary-cold-rod", "TemporaryColdRod", 3, 1000.0, false));
    runtime->registerModel("TemporaryColdBase", makeMaterial(
        "temporary-cold-base", "TemporaryColdBase", 4, 900.0, false));
}

} // namespace Nexus::HeatTransfer::Material
