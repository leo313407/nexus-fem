#include "nexus/time/bdf.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace Nexus {

BdfFormula fixedStepBdfFormula(int maximum_order, int accepted_steps)
{
    if (maximum_order < 1 || maximum_order > 3) {
        throw std::runtime_error("Fixed-step BDF order must be 1, 2, or 3");
    }
    if (accepted_steps < 0) {
        throw std::runtime_error("Fixed-step BDF accepted-step count must be nonnegative");
    }
    const int order = std::min(maximum_order, accepted_steps + 1);
    if (order == 1) { return {1, {1.0, -1.0, 0.0, 0.0}}; }
    if (order == 2) { return {2, {1.5, -2.0, 0.5, 0.0}}; }
    return {3, {11.0 / 6.0, -3.0, 1.5, -1.0 / 3.0}};
}

bool equalFixedStep(double accepted_dt, double attempted_dt)
{
    if (!std::isfinite(accepted_dt) || !std::isfinite(attempted_dt) ||
        accepted_dt <= 0.0 || attempted_dt <= 0.0) {
        return false;
    }
    const double scale = std::max({1.0, std::abs(accepted_dt), std::abs(attempted_dt)});
    return std::abs(attempted_dt - accepted_dt) <=
        64.0 * std::numeric_limits<double>::epsilon() * scale;
}

BdfFormula selectFixedStepBdf(int maximum_order, int accepted_steps,
                              double accepted_dt, double attempted_dt)
{
    if (!std::isfinite(attempted_dt) || attempted_dt <= 0.0) {
        throw std::runtime_error("Fixed-step BDF timestep must be finite and positive");
    }
    if (accepted_steps > 0 && !equalFixedStep(accepted_dt, attempted_dt)) {
        return fixedStepBdfFormula(1, accepted_steps);
    }
    return fixedStepBdfFormula(maximum_order, accepted_steps);
}

} // namespace Nexus
