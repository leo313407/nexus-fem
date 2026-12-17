#include "nexus/equation/equation_composition.hpp"
#include "nexus/equation/equation_definition.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/material/material_runtime.hpp"
#include "nexus/registry/component_registry.hpp"
#include <cmath>
#include <stdexcept>

namespace Nexus {
namespace {
struct ExternalMaterial {
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters p, PointOutput y) const {
        y[0] = p[0] * (1 + p[1] * (x[0] - p[3])) * (1 + p[2] * (x[1] - p[4]));
    }
    MFEM_HOST_DEVICE void direction(PointInput x, PointInput dx, PointParameters p,
                                    PointOutput y) const {
        y[0] = p[0] * p[1] * (1 + p[2] * (x[1] - p[4])) * dx[0] +
               p[0] * p[2] * (1 + p[1] * (x[0] - p[3])) * dx[1];
    }
};
class ExternalProvider final : public PropertyProvider {
  public:
    std::shared_ptr<PropertyProvider> clone() const override {
        return std::make_shared<ExternalProvider>(*this);
    }
    std::string name() const override {
        return "external.dual_scalar";
    }
    std::string dataHash() const override {
        return "external.dual_scalar@1";
    }
    std::vector<StateDependency> dependencies() const override {
        return {{{"temperature", 1}, {"K"}}, {{"pressure", 1}, {"Pa"}}};
    }
    bool supports(PropertyExecution e) const override {
        return e == PropertyExecution::DeviceNative;
    }
    bool supportsProperty(PropertyKey k, const std::string &phase) const override {
        return k == PropertyKey{"thermal_conductivity", 1} && phase == "solid";
    }
    void validateBinding(const PropertyBinding &b) const override {
        for (const auto *p : {"k0", "a", "b", "T0", "p0"})
            if (!b.parameters.count(p) || !std::isfinite(b.parameters.at(p)))
                throw std::runtime_error("External material missing finite parameter: " +
                                         std::string(p));
        const std::map<std::string, std::string> units = {{"k0", "W/(m K)"}, {"a", "1/K"},
                                                          {"b", "1/Pa"},     {"T0", "K"},
                                                          {"p0", "Pa"},      {"derivatives", "1"}};
        for (const auto &p : b.parameters) {
            auto u = units.find(p.first);
            if (u == units.end() || !b.parameter_units.count(p.first) ||
                canonicalUnit(b.parameter_units.at(p.first).text) != u->second)
                throw std::runtime_error("External material parameter unit/name mismatch: " +
                                         p.first);
        }
        if (b.parameters.count("derivatives") && b.parameters.at("derivatives") != 0 &&
            b.parameters.at("derivatives") != 1)
            throw std::runtime_error("derivatives must be 0 or 1");
    }
    std::shared_ptr<ScalarMaterialResponse>
    scalarResponse(const PropertyBinding &binding) const override {
        validateBinding(binding);
        const auto &p = binding.parameters;
        const bool unavailable = p.count("derivatives") && p.at("derivatives") == 0;
        const std::vector<double> data = {p.at("k0"), p.at("a"), p.at("b"), p.at("T0"), p.at("p0")};
        return std::make_shared<ScalarMaterialResponse>(
            std::vector<QuantityContract>{
                {"temperature", "temperature", "K", "Temperature supplied to material"},
                {"pressure", "pressure", "Pa", "Pressure supplied to material"}},
            QuantityContract{"conductivity", "thermal_conductivity", "W/(m K)",
                             "External scalar property"},
            ScalarMaterialResponse::Data{unavailable ? valueOnlyResponse(ExternalMaterial{}, data)
                                                     : localResponse(ExternalMaterial{}, data),
                                         dataHash()},
            unavailable ? DerivativeCapability::Unavailable : DerivativeCapability::Analytic);
    }
    double evaluate(double, const PropertyBinding &) const override {
        throw std::runtime_error("External dual material requires both named scalar states");
    }
    double evaluate(const std::map<StateKey, double> &x, const PropertyBinding &b) const override {
        const auto &p = b.parameters;
        return p.at("k0") * (1 + p.at("a") * (x.at({"temperature", 1}) - p.at("T0"))) *
               (1 + p.at("b") * (x.at({"pressure", 1}) - p.at("p0")));
    }
};
struct ScalarFlux {
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters, PointOutput y) const {
        y[0] = x[2] * x[0];
        y[1] = x[2] * x[1];
    }
    MFEM_HOST_DEVICE void direction(PointInput x, PointInput dx, PointParameters,
                                    PointOutput y) const {
        y[0] = x[2] * dx[0] + dx[2] * x[0];
        y[1] = x[2] * dx[1] + dx[2] * x[1];
    }
};
} // namespace
void registerExternalMaterial(ComponentRegistry &registry) {
    auto &materials = *registry.materialRuntime();
    materials.providers.descriptors.add(PropertyDescriptor{{"thermal_conductivity", 1},
                                                           {"W/(m K)"},
                                                           0,
                                                           {"solid"},
                                                           true,
                                                           "External demonstration property"});
    materials.providers.descriptors.add(StateDescriptor{{"temperature", 1}, {"K"}});
    materials.providers.descriptors.add(StateDescriptor{{"pressure", 1}, {"Pa"}});
    materials.providers.add(std::make_shared<ExternalProvider>());
    materials.registerModel("ExternalScalar");
    ContributionDescriptor item;
    item.description = "External scalar flux consuming a named material property";
    QuantityContract q{"temperature", "temperature", "K", "Scalar transported unknown"};
    item.ports.push_back({q, "input", true, false});
    registry.registerContribution(
        "external.scalar_flux",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece result;
            const auto field = k.bindings.at("temperature").field;
            auto config = c.system;
            if (!k.material_map.empty())
                config.material_map = k.material_map;
            if (!k.material_state.empty())
                config.material_state = k.material_state;
            LocalContribution flux;
            flux.test_field = field;
            flux.affine = true;
            flux.reads = {contributionRead(k, "temperature", EvaluationChannel::Gradient, 0),
                          contributionRead(k, "temperature", EvaluationChannel::Gradient, 1)};
            flux.tests = {{EvaluationChannel::Gradient, 0}, {EvaluationChannel::Gradient, 1}};
            flux.response = localResponse(ScalarFlux{});
            flux.materials = {bindScalarProperty(config, "thermal_conductivity", field,
                                                 *c.components.materialRuntime(), c.fields)};
            result.local_contributions.push_back(std::move(flux));
            return result;
        },
        item);
    ComponentParameterSchema schema;
    schema.required("temperature_field", ComponentParameterKind::FieldReference)
        .describe("temperature_field", "Temperature unknown", "K");
    schema.required("pressure_field", ComponentParameterKind::FieldReference)
        .describe("pressure_field", "Pressure unknown", "Pa");
    schema.required("source", ComponentParameterKind::Scalar)
        .describe("source", "Volumetric thermal source", "W/m3");
    registry.registerEquation(
        "external_material_transport",
        [](const SystemConfig &c, FieldRegistry &fields, RuntimeContext &,
           ComponentRegistry &registry, CouplingGraph &, CoefficientRegistry &) {
            const auto T = std::get<std::string>(c.parameters.at("temperature_field")),
                       p = std::get<std::string>(c.parameters.at("pressure_field"));
            if (c.equation.fields != std::vector<std::string>{T, p})
                throw std::runtime_error(
                    "External material equation requires ordered T,p unknowns");
            EquationDefinition d;
            d.fields = {T, p};
            d.quantities = {{{"temperature", "temperature", "K", "Temperature output"},
                             T,
                             "output",
                             StateLevel::Current},
                            {{"pressure", "pressure", "Pa", "Pressure output"},
                             p,
                             "output",
                             StateLevel::Current}};
            LocalContribution flux;
            flux.name = "scalar_flux";
            flux.test_field = T;
            flux.affine = true;
            flux.reads = {{T, EvaluationChannel::Gradient, 0}, {T, EvaluationChannel::Gradient, 1}};
            flux.tests = {{EvaluationChannel::Gradient, 0}, {EvaluationChannel::Gradient, 1}};
            flux.response = localResponse(ScalarFlux{});
            flux.materials = {bindScalarProperty(c, "thermal_conductivity", T,
                                                 *registry.materialRuntime(), fields)};
            d.local_contributions.push_back(std::move(flux));
            Contribution source;
            source.name = "thermal_source";
            source.test_field = T;
            source.kind = NumericalTerm::Source;
            source.scale = std::get<double>(c.parameters.at("source"));
            d.contributions.push_back(source);
            Contribution mass;
            mass.name = "pressure";
            mass.test_field = mass.trial_field = p;
            mass.kind = NumericalTerm::Mass;
            d.contributions.push_back(mass);
            source.name = "pressure_source";
            source.test_field = p;
            source.scale = 3;
            d.contributions.push_back(source);
            for (const auto &b : c.equation.boundary_conditions) {
                if (b.type != "dirichlet")
                    throw std::runtime_error("External example supports constant Dirichlet");
                EssentialCondition e;
                e.field = T;
                e.attributes = b.attributes;
                e.value = b.value;
                d.essential.push_back(e);
            }
            d.diagnostics = [T, p](const FieldRegistry &f) {
                mfem::FunctionCoefficient exact([](const mfem::Vector &x) { return 2 + x[0]; });
                mfem::ConstantCoefficient pressure(3);
                return std::map<std::string, double>{
                    {"reference_temperature_error", f.get(T).solution().ComputeL2Error(exact)},
                    {"reference_pressure_error", f.get(p).solution().ComputeL2Error(pressure)}};
            };
            return d;
        },
        false, schema);
}
} // namespace Nexus
