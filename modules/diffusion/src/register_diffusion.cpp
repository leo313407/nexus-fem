#include "nexus/registry/component_registry.hpp"
#include "nexus/equation/equation_composition.hpp"

namespace Nexus {
void registerDiffusionModule(ComponentRegistry& registry) {
    registry.registerModule("diffusion");
}
}
