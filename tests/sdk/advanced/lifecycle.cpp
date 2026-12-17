#include "lifecycle.hpp"
#include <cmath>
namespace Nexus::ExternalExample {
void registerLifecycle(ComponentRegistry &registry) {
    ComponentParameterSchema schema;
    schema.required("forcing", ComponentParameterKind::Scalar)
        .optional("member_index", ComponentParameterKind::Scalar, 0.0);
    auto declare = [](const SystemConfig &c, FieldRegistry &fields, RuntimeContext &runtime,
                      ComponentRegistry &, CouplingGraph &, CoefficientRegistry &) {
        if (c.equation.fields.size() != 1)
            throw std::runtime_error("External state member requires one field");
        const double index = std::get<double>(c.parameters.at("member_index"));
        if (index < 0 || index > 1000 || std::floor(index) != index)
            throw std::runtime_error("member_index requires a nonnegative integer");
        auto fault = std::make_shared<Fault>();
        fault->rank = runtime.size() - 1;
        fault->member = static_cast<int>(index);
        const bool steady = c.type == "external_state_member_steady";
        if (steady && std::get<bool>(c.parameters.at("fail_observation")))
            fault->phase = "steady";
        auto model = std::make_shared<MemberModel>(c.name, fields.get(c.equation.fields[0]),
                                                   runtime, static_cast<int>(index), fault);
        auto definition = declareMember(model, std::get<double>(c.parameters.at("forcing")));
        if (steady) {
            auto &terms = definition.contributions;
            terms.erase(std::remove_if(terms.begin(), terms.end(),
                                       [](const auto &c) { return c.time_derivative; }),
                        terms.end());
            definition.observe_accepted = [model](double, const FieldRegistry &) {
                ++model->physical;
                model->accepted_physical = model->physical;
                model->fail("steady", TimeState{});
            };
        }
        return definition;
    };
    registry.registerEquation("external_state_member", declare, true, schema);
    schema.optional("fail_observation", ComponentParameterKind::Boolean, false);
    registry.registerEquation("external_state_member_steady", declare, false, schema);
}
} // namespace Nexus::ExternalExample
