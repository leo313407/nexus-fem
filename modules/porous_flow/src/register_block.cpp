#include "nexus/registry/component_registry.hpp"
namespace Nexus {
void registerDarcyContributions(ComponentRegistry&);
void registerPorousFlowModule(ComponentRegistry& registry) {
    registry.registerModule("darcy");
    registerDarcyContributions(registry);
    registry.registerBoundary("natural_pressure");
    registry.registerBoundary("essential_normal_flux");
}
}
