#include "thermal_transport_properties.hpp"
#include <iomanip>
#include <set>
#include <sstream>
namespace Nexus {
namespace {
ContributionDescriptor transportDescriptor(const std::string &role) {
    ContributionDescriptor d;
    d.resource_group = "thermal.transport.properties";
    d.description = "Scalar heat transport item with shared physical properties";
    for (const auto &v : std::map<std::string, double>{{"diffusivity", 1.},
                                                       {"source_value", 0.},
                                                       {"coupling_strength", 1.},
                                                       {"supg_scale", 1.},
                                                       {"peclet_warning_threshold", 1.}})
        d.parameters.optional(v.first, ComponentParameterKind::Scalar, v.second);
    for (const auto &v : std::map<std::string, std::string>{{"capacity_coefficient", ""},
                                                            {"diffusivity_coefficient", ""},
                                                            {"source_coefficient", ""},
                                                            {"velocity_source_system", ""},
                                                            {"heat_source_system", ""},
                                                            {"exact_expression", ""},
                                                            {"source_expression", ""},
                                                            {"stabilization", "none"},
                                                            {"high_peclet_policy", "warn"}})
        d.parameters.optional(v.first, ComponentParameterKind::String, v.second);
    d.parameters.optional("advection_velocity", ComponentParameterKind::Vector,
                          std::vector<double>{});
    {
        const std::map<std::string, std::set<std::string>> keys = {
            {"storage", {"capacity_coefficient"}},
            {"diffusion", {"diffusivity", "diffusivity_coefficient"}},
            {"advection", {"advection_velocity", "velocity_source_system"}},
            {"source",
             {"source_value", "source_coefficient", "source_expression", "heat_source_system",
              "coupling_strength"}},
            {"stabilization",
             {"stabilization", "supg_scale", "diffusivity", "advection_velocity",
              "velocity_source_system"}},
            {"integral", {}},
            {"material_diagnostics", {}}};
        ComponentParameterSchema own;
        for (const auto &name : keys.at(role)) {
            const auto &value = d.parameters.definitions().at(name);
            own.optional(name, value.kind, *value.default_value);
        }
        d.parameters = std::move(own);
    }
    QuantityContract q{"temperature", "temperature", "K", "Scalar transported temperature"};
    q.families = {"H1"};
    d.ports.push_back({q, "output", true, false});
    return d;
}
std::shared_ptr<ThermalTransportProperties> transportOwner(const KernelConfig &k,
                                                           const ContributionContext &c) {
    const auto &terms = c.equation ? c.equation->kernels : c.system.equation.kernels;
    const bool storage = std::any_of(terms.begin(), terms.end(), [](const auto &term) {
        return term.time_derivative || term.type == "thermal.energy.storage";
    });
    if (!c.components.equationTransient(c.system.type) && !storage)
        throw std::runtime_error("Thermal transport lifecycle requires a transient equation; use "
                                 "thermal.conduction for steady conduction");

    const auto &port = k.bindings.at("temperature");
    if (port.time_level != "current")
        throw std::runtime_error("Thermal transport unknown port must be Current; "
                                 "freeze material inputs separately");
    auto cfg = sharedContributionConfig(k, c, port.field);
    if ((!k.fields.empty() && k.fields != std::vector<std::string>{port.field}) ||
        (!k.test_field.empty() && k.test_field != port.field))
        throw std::runtime_error("Thermal transport port differs from its unknown field");
    std::ostringstream identity;
    identity << cfg.equation.fields.front() << '|' << cfg.material_map << '|'
             << bindingIdentity(cfg.material_state);
    return c.sharedOwner<ThermalTransportProperties>("thermal.transport|" + identity.str(), [&] {
        return std::make_shared<ThermalTransportProperties>(cfg, c.fields, c.runtime, c.components,
                                                            c.coupling, c.coefficients);
    });
}
} // namespace
void registerThermalTransportContributions(ComponentRegistry &registry) {
        for (const auto *role : {"storage", "diffusion", "advection", "source", "stabilization",
                                 "integral", "material_diagnostics"}) {
            const std::string name =
                std::string("thermal.energy.") + role;
            registry.registerContribution(
                name,
                [role = std::string(role)](const KernelConfig &k, const ContributionContext &c) {
                    EquationPiece p;
                    auto model = transportOwner(k, c);
                    p.owner = model;
                    if (role == "integral") {
                        p.observations = model->observations();
                    } else if (role == "material_diagnostics") {
                        model->declareDiagnostics(p);
                    } else {
                        for (auto term : model->terms(role)) {
                            if (role != "stabilization")
                                term.name.clear();
                            p.contributions.push_back(std::move(term));
                        }
                    }
                    model->resources->attach(p);
                    return p;
                },
                transportDescriptor(role));
        }
}
} // namespace Nexus
