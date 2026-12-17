#pragma once

namespace Nexus {

class ComponentRegistry;

// Implemented per application by the CMake-generated module composition unit.
void registerBuiltModules(ComponentRegistry& registry);

} // namespace Nexus
