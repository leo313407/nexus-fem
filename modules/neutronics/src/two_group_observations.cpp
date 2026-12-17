#include "nexus/registry/component_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "two_group_data.hpp"
namespace Nexus {
void registerTwoGroupObservations(ComponentRegistry &registry) {
    registry.registerContribution(
        "neutronics.two_group.material_diagnostics",
        [](const KernelConfig &k, const ContributionContext &c) {
            auto p = Neutronics::twoGroupPiece(k, c);
            auto data = std::static_pointer_cast<Neutronics::TwoGroupData>(p.owner);
            Observation observation;
            observation.evaluate = [data](double, const FieldRegistry &,
                                          const TransientStepData *) {
                const auto [low, high] = data->family->bounds();
                const auto values = evaluateTwoGroupMaterialRange(data->xs, low, high);
                return std::map<std::string, double>{
                    {"k_infinity", values.k_infinity},
                    {"temperature", data->temperature},
                    {"temperature_min", low},
                    {"temperature_max", high},
                    {"temperature_feedback_exponential", 1.},
                    {"upscatter_enabled", 0.},
                    {"prompt_time_scale_seconds", values.prompt_time_scale},
                    {"recommended_accuracy_dt_seconds", .1 * values.prompt_time_scale},
                    {"material_temperature_projections", double(data->family->projections())}};
            };
            p.observations.push_back(std::move(observation));
            return p;
        },
        Neutronics::twoGroupDescriptor());
}
} // namespace Nexus
