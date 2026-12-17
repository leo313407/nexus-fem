#include "nexus/equation/equation_composition.hpp"
#include "nexus/material/scalar_material_response.hpp"
#include "nexus/registry/component_registry.hpp"
#include <cmath>
#include <stdexcept>

namespace Nexus {
namespace {
// Qualification law only: its empirical temperature argument is Celsius,
// while every public temperature port and stored field is in kelvin.
struct ExchangeCoefficient {
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters p, PointOutput y) const {
        const double celsius = x[0] - 273.15;
        y[0] = p[0] * (1 + p[1] * (celsius - p[2]));
    }
    MFEM_HOST_DEVICE void direction(PointInput, PointInput dx, PointParameters p,
                                    PointOutput y) const {
        y[0] = p[0] * p[1] * dx[0];
    }
};
struct ExchangeResidual {
    double sign;
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters, PointOutput y) const {
        y[0] = sign * x[2] * (x[0] - x[1]);
    }
    MFEM_HOST_DEVICE void direction(PointInput x, PointInput dx, PointParameters,
                                    PointOutput y) const {
        y[0] = sign * (dx[2] * (x[0] - x[1]) + x[2] * (dx[0] - dx[1]));
    }
};
} // namespace
void registerExternalExchange(ComponentRegistry &registry) {
    ContributionDescriptor descriptor;
    descriptor.description =
        "Paired volumetric energy exchange with explicit Celsius material input conversion";
    descriptor.parameters.required("h0", ComponentParameterKind::Scalar)
        .describe("h0", "Volumetric exchange coefficient", "W/(m3 K)")
        .required("slope", ComponentParameterKind::Scalar)
        .describe("slope", "Temperature slope", "1/K")
        .required("reference_celsius", ComponentParameterKind::Scalar)
        .describe("reference_celsius", "Empirical reference in degrees Celsius", "degC");
    for (const auto *name : {"solid", "fluid"})
        descriptor.ports.push_back(
            {QuantityContract{name, "temperature", "K", "Energy exchange temperature", {"H1"}},
             "input", true, false});
    registry.registerContribution(
        "external.energy_exchange",
        [](const KernelConfig &k, const ContributionContext &context) {
            const double h = contributionReal(k, "h0"), a = contributionReal(k, "slope"),
                         reference = contributionReal(k, "reference_celsius");
            if (!(h > 0) || !std::isfinite(a) || !std::isfinite(reference))
                throw std::runtime_error(
                    "Exchange needs positive h0 and finite empirical parameters");
            const auto solid = k.bindings.at("solid").field, fluid = k.bindings.at("fluid").field;
            if (solid == fluid ||
                (!k.test_field.empty() && k.test_field != solid && k.test_field != fluid))
                throw std::runtime_error("Exchange rows must be distinct bound temperatures");
            auto law = std::make_shared<ScalarMaterialResponse>(
                std::vector<QuantityContract>{
                    {"temperature", "temperature", "K", "Material temperature"}},
                QuantityContract{"exchange", "volumetric_heat_exchange", "W/(m3 K)",
                                 "Volumetric coefficient"},
                ScalarMaterialResponse::Data{
                    localResponse(ExchangeCoefficient{}, {h, a, reference}),
                    "external.exchange@1|" + parameterIdentity(k.parameters)},
                DerivativeCapability::Analytic);
            EquationPiece result;
            for (int side = 0; side < 2; ++side) {
                const auto &row = side ? fluid : solid;
                if (!k.test_field.empty() && k.test_field != row)
                    continue;
                LocalContribution term;
                term.name = side ? "fluid" : "solid";
                term.test_field = row;
                term.affine = true;
                term.tests = {{EvaluationChannel::Value}};
                term.reads = {contributionRead(k, "solid"), contributionRead(k, "fluid")};
                term.response = localResponse(ExchangeResidual{side ? -1. : 1.});
                // The common binder validates and composes the analytic material
                // derivative. The module supplies no FE interpolation or matrices.
                auto material_state = k.material_state;
                if (material_state.empty())
                    material_state["temperature"] = k.bindings.at("solid");
                term.materials = {
                    bindScalarMaterial("exchange", law, material_state, context.fields)};
                result.local_contributions.push_back(std::move(term));
            }
            return result;
        },
        descriptor);
}
} // namespace Nexus
