#include "nexus/material/scalar_material_trials.hpp"

#include <stdexcept>

namespace Nexus {

void ScalarMaterialTrials::bind(const std::vector<AffineScalarProperty>& laws,
                                 const std::vector<int>& element_laws,
                                 int points_per_element)
{
    points_ = static_cast<int>(element_laws.size()) * points_per_element;
    parameters_.SetSize(points_ * 7);
    auto* parameters = parameters_.HostWrite();
    for (int i = 0; i < points_; ++i) {
        const auto& law = laws.at(element_laws[i / points_per_element]);
        parameters[7 * i] = law.reference_value;
        parameters[7 * i + 1] = law.reference_state;
        parameters[7 * i + 2] = law.slope;
        parameters[7 * i + 3] = law.state_minimum;
        parameters[7 * i + 4] = law.state_maximum;
        parameters[7 * i + 5] = law.value_minimum;
        parameters[7 * i + 6] = law.value_maximum;
    }
    valid_.fill(false);
    invalid_.SetSize(points_);
    invalid_.UseDevice(true);
}

bool ScalarMaterialTrials::evaluate(EvaluationPoint point, const mfem::Vector& state)
{
    if (state.Size() != points_) { throw std::runtime_error("Material trial quadrature size changed"); }
    const auto index = static_cast<std::size_t>(point);
    auto& slot = slots_[index];
    slot.value.SetSize(points_);
    slot.derivative.SetSize(points_);
    slot.value.UseDevice(true);
    slot.derivative.UseDevice(true);
    const auto* input = state.Read();
    const auto* law = parameters_.Read();
    auto* value = slot.value.Write();
    auto* derivative = slot.derivative.Write();
    auto* invalid = invalid_.Write();
    mfem::forall(points_, [=] MFEM_HOST_DEVICE (int i) {
        const double state = input[i];
        const double slope = law[7 * i + 2];
        const double property = law[7 * i] + slope * (state - law[7 * i + 1]);
        const bool valid = state >= law[7 * i + 3] && state <= law[7 * i + 4] &&
            property >= law[7 * i + 5] && property <= law[7 * i + 6];
        value[i] = property;
        derivative[i] = slope;
        invalid[i] = valid ? 0.0 : 1.0;
    });
    valid_[index] = invalid_.Sum() == 0.0;
    return valid_[index];
}

const ScalarMaterialTrials::Data& ScalarMaterialTrials::data(EvaluationPoint point) const
{
    const auto index = static_cast<std::size_t>(point);
    if (!valid_[index]) { throw std::runtime_error("Material evaluation slot is not valid"); }
    return slots_[index];
}

} // namespace Nexus
