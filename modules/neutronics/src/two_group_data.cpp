#include "two_group_data.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/material/material_internal.hpp"
#include "nexus/neutronics/ExponentialCrossSection.hpp"
#include "nexus/neutronics/ExponentialDiffusivity.hpp"
#include "nexus/neutronics/exponential_feedback.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <iomanip>
#include <nexus/Components.hpp>
#include <sstream>
namespace Nexus::Neutronics {
namespace {
// Finite seven-property physical family. The batch owns interpolation and capture.
struct TwoGroupFeedback {
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters p, PointOutput y) const {
        for (int c = 0; c < 7; ++c)
            y[c] = exponentialFeedback(p[c], p[7 + c], p[14], x[0]);
    }
    MFEM_HOST_DEVICE void direction(PointInput x, PointInput dx, PointParameters p,
                                    PointOutput y) const {
        value(x, p, y);
        for (int c = 0; c < 7; ++c)
            y[c] *= p[7 + c] * dx[0];
    }
};
} // namespace
ContributionDescriptor twoGroupDescriptor() {
    ContributionDescriptor d;
    d.description =
        "Two-group exponential material family: Current or explicitly frozen temperature";
    for (const auto *key :
         {"diffusion", "absorption", "nu_fission", "neutron_speed", "temperature_coefficients"})
        d.parameters.required(key, ComponentParameterKind::Vector);
    d.parameters.required("downscatter", ComponentParameterKind::Scalar)
        .required("reference_temperature", ComponentParameterKind::Scalar);
    d.parameters.optional("temperature", ComponentParameterKind::Scalar, 300.)
        .optional("require_subcritical", ComponentParameterKind::Boolean, false);
    d.ports.push_back({{"temperature", "temperature", "K", "Material temperature", {"H1", "L2"}},
                       "input",
                       false,
                       true, true});
    return d;
}
std::shared_ptr<TwoGroupData> twoGroupData(const KernelConfig &k, const ContributionContext &c) {
    const auto &names = k.fields.empty() ? c.system.equation.fields : k.fields;
    if (names.size() != 2)
        throw std::runtime_error("Two-group item requires two scalar H1 fields");
    const auto &first = c.fields.get(names.front());
    for (const auto &name : names) {
        validateQuantity({"flux", "neutron_flux", "1/(m2 s)", "Group scalar flux", {"H1"}}, name,
                         c.fields);
        const auto &f = c.fields.get(name);
        if (f.space().GetMesh() != first.space().GetMesh() ||
            f.descriptor().order != first.descriptor().order)
            throw std::runtime_error("Two-group item requires equivalent scalar H1 fields");
    }
    SystemConfig parameters;
    parameters.parameters = k.parameters;
    const auto identity = parameterIdentity(k.parameters) + bindingIdentity(k.bindings);
    std::ostringstream key;
    key << first.space().GetMesh() << '|' << c.system.name << '|' << identity;
    return c.sharedOwner<TwoGroupData>("two_group.data|" + key.str(), [&] {
        auto data = std::make_shared<TwoGroupData>();
        data->xs = loadTwoGroupCrossSections(parameters);
        data->temperature = contributionReal(k, "temperature");
        const auto &xs = data->xs;
        data->values = {xs.diffusion[0], xs.diffusion[1],  xs.absorption[0], xs.absorption[1],
                        xs.downscatter,  xs.nu_fission[0], xs.nu_fission[1]};
        data->values.insert(data->values.end(), xs.beta.begin(), xs.beta.end());
        data->values.push_back(xs.reference_temperature);
        data->identity = detail::hashText(
            identity +
            parameterIdentity({{"values", data->values},
                               {"speed", std::vector<double>(xs.speed.begin(), xs.speed.end())}}));
        std::vector<std::shared_ptr<ScalarMaterialResponse>> materials;
        for (int property = 0; property < 7; ++property) {
            ComponentParameters params{{"base", data->values[property]},
                                       {"slope", xs.beta[property]},
                                       {"reference", xs.reference_temperature}};
            materials.push_back(property < 2
                                    ? Components::materialResponse<ExponentialDiffusivity>(
                                          "neutronics.exponential_diffusivity", params)
                                    : Components::materialResponse<ExponentialCrossSection>(
                                          "neutronics.exponential_cross_section", params));
        }
        data->family = std::make_shared<BoundScalarFamily>(
            k, c, "temperature", data->temperature,
            localResponse(TwoGroupFeedback{}, data->values), std::move(materials));
        data->temperature = data->family->uniformValue();
        const auto range = evaluateTwoGroupMaterialRange(xs, data->temperature, data->temperature);
        if (std::get<bool>(k.parameters.at("require_subcritical")) && range.k_infinity >= 1.)
            throw std::runtime_error("Two-group fixed-source material must remain subcritical at "
                                     "the configured temperature");

        data->family->validate_range = [xs](double low, double high) {
            evaluateTwoGroupMaterialRange(xs, low, high);
        };
        return data;
    });
}
EquationPiece twoGroupPiece(const KernelConfig &k, const ContributionContext &c) {
    EquationPiece p;
    auto data = twoGroupData(k, c);
    p.owner = data;
    p.data_identities["cross_sections"] = data->identity;
    data->family->attach(p);
    return p;
}
} // namespace Nexus::Neutronics
