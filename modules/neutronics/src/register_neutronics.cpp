#include "nexus/config/case_config.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/neutronics/frozen_formulas.hpp"
#include "nexus/registry/component_registry.hpp"

#include <stdexcept>

namespace Nexus {
void registerMultigroupContributions(ComponentRegistry &);
void registerTwoGroupContributions(ComponentRegistry &);
void registerPrecursorContributions(ComponentRegistry &);
void registerNeutronCouplingContributions(ComponentRegistry &);
namespace {

double parameter(const CoefficientConfig &config, const std::string &name) {
    const auto found = config.parameters.find(name);
    if (found == config.parameters.end()) {
        throw std::runtime_error("Coefficient " + config.type + " requires parameter: " + name);
    }
    return found->second;
}

} // namespace

void registerNeutronicsModule(ComponentRegistry &registry) {
    registry.registerModule("neutronics");
    registerMultigroupContributions(registry);
    registerTwoGroupContributions(registry);
    registerPrecursorContributions(registry);
    registerNeutronCouplingContributions(registry);
    registry.registerBoundary("vacuum");
    registry.registerBoundary("reflective");
    registry.registerBoundary("albedo");
    registry.registerCoefficient("coupled_feedback", [](const CoefficientConfig &config,
                                                        mfem::FiniteElementSpace &space,
                                                        Field &field, CouplingGraph &coupling,
                                                        const std::string &system_name) {
        return bindFrozenCoefficient(config, space, field, coupling, system_name, {{"field", ""}},
                                     linearFeedbackResponse(parameter(config, "base"),
                                                            parameter(config, "slope"),
                                                            parameter(config, "reference")));
    });
    registry.registerCoefficient("coupled_fission", [](const CoefficientConfig &config,
                                                       mfem::FiniteElementSpace &space,
                                                       Field &field, CouplingGraph &coupling,
                                                       const std::string &system_name) {
        return bindFrozenCoefficient(
            config, space, field, coupling, system_name, {{"", ""}, {"flux_system", ""}},
            fissionHeatResponse(parameter(config, "ef"), parameter(config, "sigma0"),
                                parameter(config, "alpha"), parameter(config, "reference")));
    });
}

} // namespace Nexus
