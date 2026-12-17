#include "nexus/config/case_config.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"

namespace Nexus {
void registerThermalContributions(ComponentRegistry&);
void registerAdvectiveHeatContribution(ComponentRegistry&);
void registerThermalTransportContributions(ComponentRegistry&);

void registerHeatTransferModule(ComponentRegistry& registry)
{
    registry.registerModule("thermal");
    registerThermalContributions(registry);
    registerAdvectiveHeatContribution(registry);
    registerThermalTransportContributions(registry);
    registry.registerBoundary("dirichlet");
    registry.registerBoundary("neumann");
    registry.registerBoundary("convective");
    registry.registerBoundary("robin");
}

} // namespace Nexus
