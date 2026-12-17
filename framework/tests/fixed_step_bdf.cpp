#include "nexus/time/bdf.hpp"
#include "nexus/time/vector_history.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {

void require(bool condition, const char* message)
{
    if (!condition) { throw std::runtime_error(message); }
}

bool near(double lhs, double rhs)
{
    return std::abs(lhs - rhs) <= 1.0e-14;
}

} // namespace

int main()
{
    using namespace Nexus;

    const auto first = fixedStepBdfFormula(3, 0);
    const auto second = fixedStepBdfFormula(3, 1);
    const auto third = fixedStepBdfFormula(3, 2);
    require(first.order == 1 && near(first.coefficient[0], 1.0) &&
            near(first.coefficient[1], -1.0), "BDF1 startup formula is incorrect");
    require(second.order == 2 && near(second.coefficient[0], 1.5) &&
            near(second.coefficient[1], -2.0) && near(second.coefficient[2], 0.5),
            "BDF2 startup formula is incorrect");
    require(third.order == 3 && near(third.coefficient[0], 11.0 / 6.0) &&
            near(third.coefficient[1], -3.0) && near(third.coefficient[2], 1.5) &&
            near(third.coefficient[3], -1.0 / 3.0), "BDF3 formula is incorrect");

    require(equalFixedStep(1.0e-5, 1.0e-5 + 1.0e-20),
            "Roundoff-equivalent timesteps must compare equal");
    require(!equalFixedStep(1.0e-5, 0.5e-5),
            "A physically shortened timestep must not compare equal");
    require(selectFixedStepBdf(3, 5, 1.0e-5, 1.0e-5 + 1.0e-20).order == 3,
            "Equal terminal timestep unexpectedly fell back from BDF3");
    require(selectFixedStepBdf(3, 5, 1.0e-5, 0.5e-5).order == 1,
            "Changed timestep must fall back to BDF1");

    mfem::Vector state(2);
    state[0] = 1.0;
    state[1] = 2.0;
    VectorHistory history(3);
    history.initialize(state);
    history.captureAccepted(state);
    state = 4.0;
    history.reject(state);
    require(near(state[0], 1.0) && near(state[1], 2.0),
            "Vector-history rejection did not restore the accepted state");
    history.accept(state);
    require(history.size() == 2, "Vector-history acceptance did not advance history");

    std::cout << "fixed-step BDF and vector-history checks passed\n";
    return 0;
}
