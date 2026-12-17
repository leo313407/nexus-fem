#pragma once
#include "nexus/material/material.hpp"
#include "nexus/materiallibrary/providers/constant_provider.hpp"
#include "nexus/materiallibrary/providers/analytic_provider.hpp"
#include "nexus/materiallibrary/providers/table_provider.hpp"
namespace Nexus::MaterialLibrary {
std::shared_ptr<PropertyProvider> stagedConstantProvider();
std::shared_ptr<PropertyProvider> linearTemperatureProvider(bool staged);
void registerProviders(PropertyProviderRegistry& registry);
void registerMaterialModels(MaterialRuntime& runtime);
}
