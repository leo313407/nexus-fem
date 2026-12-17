#include "nexus/diagnostics/standard_observations.hpp"
#include "nexus/coefficient/native_scalar_traits.hpp"
#include "nexus/diagnostics/domain_integral.hpp"
#include "nexus/diagnostics/scalar_integral.hpp"
#include "nexus/diagnostics/scalar_l2_observation.hpp"
#include "nexus/discretization/stabilization.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/time/step_data.hpp"
#include <iostream>
#include <typeinfo>
namespace Nexus {
Observation scalarErrorObservation(Field &field, std::shared_ptr<mfem::Coefficient> exact) {
    Observation o;
    o.event = ObservationEvent::AfterStep;
    auto evaluator = std::make_shared<ScalarL2Observation>();
    o.evaluate = [&field, exact, evaluator](double time, const FieldRegistry &,
                                            const TransientStepData *) {
        exact->SetTime(time);
        return std::map<std::string, double>{{"", evaluator->evaluate(field.solution(), *exact)}};
    };
    return o;
}
Observation scalarBoundsObservation(Field &field, RuntimeContext &runtime) {
    Observation o;
    o.initial = true;
    o.event = ObservationEvent::AfterStep;
    o.evaluate = [&field, &runtime](double, const FieldRegistry &, const TransientStepData *) {
        return std::map<std::string, double>{{"min", runtime.min(field.solution().Min())},
                                             {"max", runtime.max(field.solution().Max())}};
    };
    return o;
}
Observation scalarIntegralObservation(Field &field, mfem::Coefficient *weight, double reference) {
    Observation o;
    o.initial = true;
    o.event = ObservationEvent::AfterStep;
    o.differences = {{"change", ""}};
    auto integral = std::make_shared<ScalarIntegral>();
    o.evaluate = [&field, weight, reference, integral](double, const FieldRegistry &,
                                                       const TransientStepData *) {
        const auto *constant = nativeConstant(weight);
        const double value = constant && reference == 0.
                                 ? constant->constant * integral->evaluate(field.solution())
                             : weight ? weightedDomainIntegral(field.solution(), *weight, reference)
                                      : integral->evaluate(field.solution());
        return std::map<std::string, double>{{"", value}};
    };
    return o;
}
Observation equationBalanceObservation(Field &field, double absolute_reference) {
    if (!(absolute_reference > 0))
        throw std::runtime_error("Balance requires positive absolute reference");
    Observation o;
    o.event = ObservationEvent::AfterStep;
    o.requires_step_data = true;
    o.evaluate = [&field, absolute_reference](double, const FieldRegistry &,
                                              const TransientStepData *d) {
        if (!d)
            throw std::runtime_error("Equation balance requires step data");
        std::optional<TransientStepData> local;
        if (d->fieldRanges().size() != 1 || !d->fieldRanges().count(field.descriptor().name)) {
            local = d->member({field.descriptor().name}, "");
            d = &*local;
        }
        d->requireCompleteRoles({"accumulation", "diffusion", "advection", "stabilization_time",
                                 "stabilization_streamline", "boundary_loss"},
                                {"stabilization_source", "source", "boundary_flux"});
        auto action = [&](const std::string &name, bool time = false) {
            if (d->hasResidualRole(name))
                return time ? d->timeDerivativeAction(name) : d->residualAction(name);
            mfem::Vector zero(d->solution().Size());
            zero = 0.;
            return zero;
        };
        auto accumulation = action("accumulation", true);
        auto diffusion = action("diffusion");
        auto advection = action("advection");
        auto stabilization = action("stabilization_time", true);
        stabilization += action("stabilization_streamline");
        if (auto *load = d->load("stabilization_source"))
            stabilization -= *load;
        mfem::Vector source(d->solution().Size());
        source = 0.;
        if (auto *load = d->load("source"))
            source = *load;
        mfem::Vector boundary(d->solution().Size());
        boundary = 0.;
        if (auto *load = d->load("boundary_flux"))
            boundary = *load;
        boundary -= action("boundary_loss");
        mfem::Vector residual(accumulation);
        residual += diffusion;
        residual += advection;
        residual += stabilization;
        residual -= source;
        residual -= boundary;
        mfem::Vector reaction(residual.Size());
        reaction = 0.;
        mfem::Vector essential;
        residual.GetSubVector(d->essentialDofs(), essential);
        reaction.SetSubVector(d->essentialDofs(), essential);
        const auto values = constantTestPairings(
            field.space(), {&accumulation, &diffusion, &advection, &stabilization, &source,
                            &boundary, &reaction, &residual});
        const double residual_value = values[7] - values[6];
        double scale = 0;
        for (int i = 0; i < 7; ++i)
            scale += std::abs(values[i]);
        return std::map<std::string, double>{
            {"accumulation", values[0]},
            {"diffusion", values[1]},
            {"advection", values[2]},
            {"stabilization", values[3]},
            {"source", values[4]},
            {"boundary_flux", values[5]},
            {"dirichlet_reaction", values[6]},
            {"residual", residual_value},
            {"residual_normalized",
             std::abs(residual_value) / std::max(absolute_reference, scale)}};
    };
    return o;
}
Observation transportNumbersObservation(Field &field, mfem::VectorCoefficient *velocity,
                                        double diffusivity, double threshold, std::string policy,
                                        bool stabilized, RuntimeContext &runtime) {
    if (!std::isfinite(threshold) || !std::isfinite(diffusivity) || diffusivity <= 0 ||
        threshold <= 0 || (policy != "allow" && policy != "warn" && policy != "error"))
        throw std::runtime_error("Invalid transport observation policy");
    Observation o;
    o.event = ObservationEvent::BeforeStep;
    o.evaluate = [&field, velocity, diffusivity, threshold, policy, stabilized,
                  &runtime](double, const FieldRegistry &, const TransientStepData *) {
        const auto n = velocity
                           ? elementAdvectionDiffusionRatio(field.space(), *velocity, diffusivity)
                           : ElementTransportNumbers{};
        if (!stabilized && n.maximum > threshold) {
            if (policy == "error")
                throw std::runtime_error(
                    "Element Peclet exceeds the configured unstabilized limit");
            if (policy == "warn" && runtime.isRoot())
                std::cerr << "WARNING: unstabilized transport exceeds element Peclet threshold\n";
        }
        return std::map<std::string, double>{
            {"min", n.minimum}, {"max", n.maximum}, {"mean", n.mean}};
    };
    return o;
}
} // namespace Nexus
