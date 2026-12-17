#include "nexus/coefficient/expression_scalar_coefficient.hpp"
#include "nexus/config/system_settings.hpp"
#include "thermal_transport_properties.hpp"
#include <fstream>
namespace Nexus {
namespace {
ThermalParameters thermalParameters(const SystemConfig &config) {
    ThermalParameters parameters;
    parameters.system_name = config.name;
    parameters.source_expression = systemString(config, "source_expression");
    parameters.diffusivity = systemReal(config, "diffusivity", 1.0);
    parameters.source_value = systemReal(config, "source_value", 0.0);
    parameters.coupling_strength = systemReal(config, "coupling_strength", 1.0);
    parameters.velocity_source_system = systemString(config, "velocity_source_system");
    parameters.heat_source_system = systemString(config, "heat_source_system");
    parameters.advection_velocity = systemVector(config, "advection_velocity");
    parameters.stabilization = systemString(config, "stabilization", "none");
    parameters.supg_scale = systemReal(config, "supg_scale", 1.0);
    return parameters;
}

} // namespace
ThermalTransportProperties::ThermalTransportProperties(SystemConfig cfg, FieldRegistry &fields,
                                             RuntimeContext &rt, ComponentRegistry &registry,
                                             CouplingGraph &graph,
                                             CoefficientRegistry &coefficient_registry)
    : config(std::move(cfg)), runtime(rt), components(registry), coupling(graph),
      coefficients(coefficient_registry), temperature(fields.get(config.equation.fields.at(0))),
      parameters(thermalParameters(config)),
      assembly(config.assembly == "auto" ? (runtime.usesDevice() ? "partial" : "full")
                                         : config.assembly) {
    if (config.equation.fields.size() != 1 || temperature.descriptor().family != "H1" ||
        temperature.descriptor().components != 1 || !temperature.isParallel())
        throw std::runtime_error("Transient thermal requires one scalar H1 ParMesh field");
    resources = std::make_shared<FieldResources>(
        config, temperature, fields, runtime, components, coupling, coefficients);
    accepted = resources->materials();
    material_mode = bool(accepted);
    material = components.materialRuntime();
    if (material_mode) {
        if (!material)
            throw std::runtime_error("Material runtime is not initialized");
        for (const auto &b : config.equation.boundary_conditions)
            if ((b.type == "dirichlet" && b.unit != "K") ||
                (b.type == "neumann" && b.unit != "W/m2") ||
                ((b.type == "convective" || b.type == "robin") &&
                 (b.unit != "W/(m2 K)" || b.exterior_unit != "K")))
                throw std::runtime_error("Material thermal boundary has missing or non-SI units");
    }
}
ScalarCoefficient &ThermalTransportProperties::scalarCoefficient(const std::string &setting,
                                                            double fallback) {
    return resources->scalar(systemString(config, setting), fallback);
}
mfem::Coefficient &ThermalTransportProperties::capacityCoefficient() {
    if (capacity_)
        return *capacity_;
    if (material_mode) {
        if (!systemString(config, "capacity_coefficient").empty())
            throw std::runtime_error(
                "Material mode conflicts with old thermal setting: capacity_coefficient");
        density = accepted->acquire({"mass_density", 1});
        heat_capacity = accepted->acquire({"specific_heat_capacity", 1});
        capacity_product = std::make_unique<mfem::ProductCoefficient>(density->coefficient(),
                                                                      heat_capacity->coefficient());
        capacity_ = capacity_product.get();
    } else
        capacity_ = &scalarCoefficient("capacity_coefficient", 1.).coefficient();
    return *capacity_;
}
mfem::Coefficient &ThermalTransportProperties::diffusionCoefficient() {
    if (diffusion_)
        return *diffusion_;
    if (material_mode) {
        if (config.parameters.count("diffusivity") ||
            !systemString(config, "diffusivity_coefficient").empty())
            throw std::runtime_error(
                "Material mode conflicts with old thermal setting: diffusivity");
        conductivity = accepted->acquire({"thermal_conductivity", 1});
        diffusion_ = &conductivity->coefficient();
    } else {
        if (parameters.diffusivity <= 0)
            throw std::runtime_error("Transient thermal diffusivity must be positive");
        diffusion_ =
            &scalarCoefficient("diffusivity_coefficient", parameters.diffusivity).coefficient();
    }
    return *diffusion_;
}
mfem::Coefficient &ThermalTransportProperties::sourceCoefficient() {
    if (source_)
        return *source_;
    if (material_mode) {
        if (!systemString(config, "source_coefficient").empty())
            throw std::runtime_error(
                "Material mode requires source_value/source_unit, not source_coefficient");
        if ((config.parameters.count("source_value") || parameters.source_value != 0.) &&
            canonicalUnit(config.source_unit) != "W/m3")
            throw std::runtime_error("Material thermal source_value requires source_unit=W/m3");
        if (!parameters.heat_source_system.empty())
            throw std::runtime_error(
                "Material thermal mode does not support automatic coupled heat sources");
        if (accepted->contains({"thermal_source", 1}))
            source_property = accepted->acquire({"thermal_source", 1});
    }
    if (!parameters.source_expression.empty()) {
        explicit_source = resources->expression(parameters.source_expression);
        source_ = &explicit_source->coefficient();
    } else if (!parameters.heat_source_system.empty()) {
        coupled_source = resources->transferred(parameters.heat_source_system, "heat_source");
        source_ = &coupled_source->coefficient();
        source_is_quadrature = true;
    } else if (source_property) {
        source_ = &source_property->coefficient();
        source_is_quadrature = true;
    } else {
        auto &value = scalarCoefficient("source_coefficient", parameters.source_value);
        source_ = &value.coefficient();
        source_is_quadrature = value.usesQuadratureData();
    }
    return *source_;
}
BoundVectorCoefficient &ThermalTransportProperties::velocity() {
    if (velocity_)
        return *velocity_;
    if (material_mode &&
        (!parameters.advection_velocity.empty() || !parameters.velocity_source_system.empty()))
        throw std::runtime_error("Material thermal mode does not support advection or SUPG");
    if (!parameters.advection_velocity.empty() &&
        static_cast<int>(parameters.advection_velocity.size()) !=
            temperature.space().GetMesh()->Dimension())
        throw std::runtime_error(
            "Transient thermal advection_velocity must match the mesh dimension");
    if (!parameters.advection_velocity.empty() && !parameters.velocity_source_system.empty())
        throw std::runtime_error("Transient thermal accepts either advection_velocity or "
                                 "velocity_source_system, not both");
    velocity_ = std::make_unique<BoundVectorCoefficient>(parameters.advection_velocity, coupling,
                                                         parameters.velocity_source_system,
                                                         config.name, "advection_velocity");
    return *velocity_;
}
} // namespace Nexus
