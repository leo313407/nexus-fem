#include "nexus/diagnostics/observation_components.hpp"
#include "nexus/coefficient/bound_vector_coefficient.hpp"
#include "nexus/config/system_settings.hpp"
#include "nexus/diagnostics/scalar_l2_observation.hpp"
#include "nexus/diagnostics/standard_observations.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/registry/component_registry.hpp"
#include <cmath>
namespace Nexus {
void declareObservationParameters(ContributionDescriptor &d) {
    d.parameters
        .enumeration("execute_on", false,
                     {"output", "initial", "before_step", "after_step", "accepted"},
                     std::string("output"))
        .optional("initial", ComponentParameterKind::Boolean, false)
        .optional("every", ComponentParameterKind::Scalar, 1.)
        .describe("execute_on", "Observation event; step events require a transient equation")
        .describe("initial", "Also sample the initialized transient field")
        .describe("every",
                  "Positive integer accepted-step index interval; output/initial require one", "1");
}
EquationPiece scheduleObservation(EquationPiece p, const KernelConfig &k) {
    Observation o;
    const auto event = contributionString(k, "execute_on");
    o.event = event == "initial"       ? ObservationEvent::Initial
              : event == "before_step" ? ObservationEvent::BeforeStep
              : event == "after_step"  ? ObservationEvent::AfterStep
              : event == "accepted"    ? ObservationEvent::Accepted
                                       : ObservationEvent::Output;
    o.initial = std::get<bool>(k.parameters.at("initial"));
    const double every = contributionReal(k, "every");
    if (every < 1 || every != std::floor(every) || every > 2147483647.)
        throw std::runtime_error("Observation every requires a positive integer");
    o.every = static_cast<int>(every);
    auto evaluate = std::move(p.diagnostics);
    o.evaluate = [evaluate, prepare = p.prepare](double time, const FieldRegistry &f,
                                                 const TransientStepData *) {
        if (prepare)
            prepare(time);
        return evaluate(f);
    };
    p.observations.push_back(std::move(o));
    return p;
}

void registerScheduledObservations(ComponentRegistry &registry) {
    ContributionDescriptor balance;
    balance.description = "Discrete weak balance including essential reactions: native roles after_step, or full residual at acceptance/output";
    balance.parameters.optional("absolute_reference", ComponentParameterKind::Scalar, 1.)
        .enumeration("decomposition",false,{"roles","residual"},"roles");
    registry.registerContribution(
        "equation_balance",
        [](const KernelConfig &k, const ContributionContext &c) {
            if (k.test_field.empty())
                throw std::runtime_error("equation_balance requires test_field");
            EquationPiece p;
            if(contributionString(k,"decomposition")=="residual") {
                const auto& field=c.fields.get(k.test_field).descriptor();
                const double reference=contributionReal(k,"absolute_reference");
                if((field.family!="H1"&&field.family!="L2")||field.components!=1||!std::isfinite(reference)||reference<=0)
                    throw std::runtime_error("Residual balance requires a scalar H1/L2 row and a positive absolute_reference");
                p.residual_balances[""]={k.test_field,reference};return p;
            }
            p.observations.push_back(equationBalanceObservation(
                c.fields.get(k.test_field), contributionReal(k, "absolute_reference")));
            return p;
        },
        balance);
    ContributionDescriptor integral;
    integral.description = "Scalar domain total and change since last accepted sample";
    registry.registerContribution(
        "scalar_total",
        [](const KernelConfig &k, const ContributionContext &c) {
            if (k.test_field.empty())
                throw std::runtime_error("scalar_total requires test_field");
            EquationPiece p;
            p.observations.push_back(scalarIntegralObservation(c.fields.get(k.test_field)));
            return p;
        },
        integral);
    ContributionDescriptor transport;
    transport.parameters.optional("velocity", ComponentParameterKind::Vector, std::vector<double>{})
        .optional("velocity_source_system", ComponentParameterKind::String, std::string{})
        .optional("diffusivity", ComponentParameterKind::Scalar, 1.)
        .optional("threshold", ComponentParameterKind::Scalar, 1.)
        .enumeration("policy", false, {"allow", "warn", "error"}, std::string("warn"))
        .optional("stabilized", ComponentParameterKind::Boolean, false);
    registry.registerContribution(
        "transport_numbers",
        [](const KernelConfig &k, const ContributionContext &c) {
            if (k.test_field.empty())
                throw std::runtime_error("transport_numbers requires test_field");
            auto &f = c.fields.get(k.test_field);
            const auto values = std::get<std::vector<double>>(k.parameters.at("velocity"));
            if (!values.empty() && int(values.size()) != f.space().GetMesh()->SpaceDimension())
                throw std::runtime_error("Transport velocity dimension mismatch");
            auto velocity = std::make_shared<BoundVectorCoefficient>(
                values, c.coupling, contributionString(k, "velocity_source_system"), c.system.name,
                "advection_velocity");
            EquationPiece p;
            p.owner = velocity;
            auto o = transportNumbersObservation(
                f, velocity->coefficient(), contributionReal(k, "diffusivity"),
                contributionReal(k, "threshold"), contributionString(k, "policy"),
                std::get<bool>(k.parameters.at("stabilized")), c.runtime);
            auto evaluate = o.evaluate;
            o.evaluate = [evaluate, velocity](double t, const FieldRegistry &fields,
                                              const TransientStepData *step) {
                auto result = evaluate(t, fields, step);
                result["velocity_norm"] = velocity->norm();
                return result;
            };
            p.observations.push_back(std::move(o));
            return p;
        },
        transport);
}
} // namespace Nexus
