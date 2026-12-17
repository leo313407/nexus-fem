#include "nexus/equation/equation_definition.hpp"
#include "nexus/registry/component_registry.hpp"
#include <stdexcept>
namespace Nexus {
void registerExternalMaterial(ComponentRegistry &);
void registerExternalExchange(ComponentRegistry &);
namespace ExternalExample {
void registerLifecycle(ComponentRegistry &);
}
namespace {
// A different constitutive law from every built-in module. Only point physics
// and its exact directional derivative are supplied by the external developer.
struct CubicTransport {
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters p, PointOutput out) const {
        out[0] = p[0] * (x[0] * x[0] * x[0] - 1);
        out[1] = x[1];
        out[2] = x[2];
    }
    MFEM_HOST_DEVICE void direction(PointInput x, PointInput dx, PointParameters p,
                                    PointOutput out) const {
        out[0] = p[0] * 3 * x[0] * x[0] * dx[0];
        out[1] = dx[1];
        out[2] = dx[2];
    }
};
} // namespace
void registerMyPhysics(ComponentRegistry &registry) {
    registry.registerModule("my_physics");
    registerExternalMaterial(registry);
    registerExternalExchange(registry);
    ExternalExample::registerLifecycle(registry);
    ComponentParameterSchema schema;
    schema.required("reaction_strength", ComponentParameterKind::Scalar)
        .describe("reaction_strength", "Cubic reaction multiplier", "1");
    schema.required("reference_field", ComponentParameterKind::FieldReference)
        .describe("reference_field", "Scalar concentration unknown");
    registry.registerEquation(
        "cubic_transport",
        [](const SystemConfig &config, FieldRegistry &, RuntimeContext &, ComponentRegistry &,
           CouplingGraph &, CoefficientRegistry &) {
            if (config.equation.fields.size() != 1)
                throw std::runtime_error("cubic_transport requires one scalar field");
            const auto &u = config.equation.fields[0];
            if (std::get<std::string>(config.parameters.at("reference_field")) != u)
                throw std::runtime_error("reference_field must bind the unknown");
            EquationDefinition equation;
            equation.fields = {u};
            LocalContribution c;
            c.name = "cubic_reaction_and_flux";
            c.test_field = u;
            c.reads = {{u, EvaluationChannel::Value},
                       {u, EvaluationChannel::Gradient, 0},
                       {u, EvaluationChannel::Gradient, 1}};
            c.tests = {{EvaluationChannel::Value},
                       {EvaluationChannel::Gradient, 0},
                       {EvaluationChannel::Gradient, 1}};
            c.response = localResponse(
                CubicTransport{}, {std::get<double>(config.parameters.at("reaction_strength"))});
            equation.local_contributions.push_back(std::move(c));
            return equation;
        },
        false, schema);
}
} // namespace Nexus
