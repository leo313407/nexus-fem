#pragma once

#include "nexus/runtime/evaluation_point.hpp"
#include "mfem.hpp"

#include <array>
#include <limits>
#include <vector>

namespace Nexus {

struct AffineScalarProperty {
    double reference_value;
    double reference_state;
    double slope;
    double state_minimum;
    double state_maximum;
    double value_minimum = std::numeric_limits<double>::min();
    double value_maximum = std::numeric_limits<double>::max();
};

// Parameter storage belongs to the discretization. Each evaluation slot owns
// its material values so a line search cannot overwrite the Krylov base.
class ScalarMaterialTrials {
public:
    struct Data {
        mfem::Vector value;
        mfem::Vector derivative;
    };

    void bind(const std::vector<AffineScalarProperty>& laws,
              const std::vector<int>& element_laws, int points_per_element);
    bool evaluate(EvaluationPoint point, const mfem::Vector& state);
    const Data& data(EvaluationPoint point) const;

private:
    mfem::Vector parameters_;
    mfem::Vector invalid_;
    std::array<Data, 3> slots_;
    std::array<bool, 3> valid_{};
    int points_ = 0;
};

} // namespace Nexus
