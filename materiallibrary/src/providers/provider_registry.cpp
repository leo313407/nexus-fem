#include "nexus/materiallibrary/providers/provider_registry.hpp"
namespace Nexus::MaterialLibrary {
void registerProviders(PropertyProviderRegistry& registry)
{
    for (const auto& item : {std::pair{"mass_density", "kg/m3"}, std::pair{"specific_heat_capacity", "J/(kg K)"}, std::pair{"thermal_conductivity", "W/(m K)"}})
        registry.descriptors.add(PropertyDescriptor{{item.first, 1}, {item.second}, 0, {"solid", "liquid"}, true, item.first});
    registry.descriptors.add(StateDescriptor{{"temperature", 1}, {"K"}}); registry.descriptors.add(StateDescriptor{{"pressure", 1}, {"Pa"}});
    registry.add(constantProvider()); registry.add(quadraticProvider()); registry.add(table2DProvider());
    registry.add(stagedConstantProvider());
    registry.add(linearTemperatureProvider(false));
    registry.add(linearTemperatureProvider(true));
}
}
