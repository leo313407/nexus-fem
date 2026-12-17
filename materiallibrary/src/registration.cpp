#include "nexus/materiallibrary/registration.hpp"
#include "nexus/materiallibrary/providers/provider_registry.hpp"
#include "nexus/registry/component_registry.hpp"
#include <stdexcept>
namespace Nexus::MaterialLibrary {
void registerMaterialLibrary(Nexus::ComponentRegistry& registry)
{
    auto* runtime = registry.materialRuntime();
    if (!runtime) throw std::runtime_error("MaterialLibrary registration requires an attached material runtime");
    registerProviders(runtime->providers); registerMaterialModels(*runtime);
}
}
