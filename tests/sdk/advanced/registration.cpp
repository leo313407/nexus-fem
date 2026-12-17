#include "nexus/registry/component_registry.hpp"
namespace Nexus {
void registerMyPhysics(ComponentRegistry&);
void registerBuiltModules(ComponentRegistry& registry){registerMyPhysics(registry);}
}
