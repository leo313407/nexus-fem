#include "CubicReaction.hpp"

Nexus::Parameters CubicReaction::validParams() {
    Nexus::Parameters parameters;
    parameters.description("Cubic reaction rate * (u^3 - 1)");
    parameters.input("concentration", "concentration", "1");
    parameters.real("rate", 2.0, "1", "Reaction multiplier");
    return parameters;
}

CubicReaction::CubicReaction(const Nexus::Parameters &parameters)
    : concentration_(parameters.input("concentration")), rate_(parameters.real("rate")) {}

MFEM_HOST_DEVICE double CubicReaction::value(Nexus::Point state) const {
    const double u = state[concentration_];
    return rate_ * (u * u * u - 1.0);
}

MFEM_HOST_DEVICE double CubicReaction::direction(Nexus::Point state, Nexus::Point delta) const {
    const double u = state[concentration_];
    return 3.0 * rate_ * u * u * delta[concentration_];
}
