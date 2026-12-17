#pragma once
#include "nexus/Boundary.hpp"
#include "nexus/authoring/detail/point_formula.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/material/material_runtime.hpp"
namespace Nexus::Authoring {
template<class T> void registerKernel(ComponentRegistry& registry, const std::string& name, bool functional = false) {
    static_assert(HasDirection<T>::value, "A Current kernel must supply an analytic direction");
    static_assert(std::is_trivially_copyable<T>::value, "Kernel stores value parameters and input handles");
    const auto schema = T::validParams();
    ContributionDescriptor descriptor;
    descriptor.description = schema.description();
    descriptor.parameters = schema.schema();
    for (const auto& q : schema.inputs()) descriptor.ports.push_back({q, "input", true, false});
    registry.registerContribution(name, [schema, name, functional](const KernelConfig& config, const ContributionContext& context) {
        if (config.test_field.empty()) throw std::runtime_error("Kernel requires test_field: " + config.name);
        LocalContribution term;
        term.test_field = config.test_field;
        term.integral = functional;
        term.output_field = config.output_field;
        if (!functional && !config.output_field.empty())
            throw std::runtime_error("output_field requires a functional observation");
        term.boundary = std::is_base_of<BoundaryFluxKernel,T>::value ||
                        std::is_base_of<BoundaryValueKernel,T>::value;
        if (term.boundary && context.fields.get(config.test_field).descriptor().family != "H1")
            throw std::runtime_error("Boundary response requires a scalar H1 test field");
        const int dimension = context.fields.get(config.test_field).space().GetMesh()->SpaceDimension();
        if constexpr (std::is_base_of<FluxKernel, T>::value)
            for (int d = 0; d < dimension; ++d)
                term.tests.push_back({term.boundary ? EvaluationChannel::NormalValue : EvaluationChannel::Gradient, d});
        else term.tests = {{EvaluationChannel::Value, 0}};
        term.affine = schema.isAffine();
        for (std::size_t i = 0; i < schema.inputs().size(); ++i) {
            const auto& q = schema.inputs()[i];
            if (schema.isGradient(i))
                for (int d = 0; d < dimension; ++d) term.reads.push_back(contributionRead(config, q.name, EvaluationChannel::Gradient, d));
            else term.reads.push_back(contributionRead(config, q.name));
        }
        auto binding = context.system;
        if (!config.material_map.empty()) binding.material_map = config.material_map;
        if (!config.material_state.empty()) binding.material_state = config.material_state;
        for (const auto& q : schema.materials()) {
            auto use = bindScalarProperty(binding, q.quantity, term.test_field,
                *context.components.materialRuntime(), context.fields, term.boundary);
            if (canonicalUnit(use.material->output().unit) != canonicalUnit(q.unit))
                throw std::runtime_error("Kernel material input unit mismatch: " + q.name);
            use.name = q.name;
            term.materials.push_back(std::move(use));
        }
        term.response = localResponse(Formula<T>{T(schema.resolved(config.parameters, dimension)), dimension});
        EquationPiece piece;
        piece.formula_revisions[name] = schema.checkpointRevision();
        if (functional) piece.accepted_metrics.emplace("",std::move(term));
        else piece.local_contributions.push_back(std::move(term));
        return piece;
    }, descriptor);
}
}
