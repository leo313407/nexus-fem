#pragma once

#include <array>

namespace Nexus {

struct BdfFormula {
    int order = 0;
    std::array<double, 4> coefficient{};
};

BdfFormula fixedStepBdfFormula(int maximum_order, int accepted_steps);
bool equalFixedStep(double accepted_dt, double attempted_dt);
BdfFormula selectFixedStepBdf(int maximum_order, int accepted_steps,
                              double accepted_dt, double attempted_dt);

} // namespace Nexus
