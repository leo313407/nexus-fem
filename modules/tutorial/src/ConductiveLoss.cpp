#include "ConductiveLoss.hpp"
#include <stdexcept>

Nexus::Parameters ConductiveLoss::validParams() {
    Nexus::Parameters p;
    p.description("Volumetric loss k(T,p) * (T - reference) / length^2");
    p.input("temperature", "temperature", "K");
    p.material("conductivity", "thermal_conductivity", "W/(m K)");
    p.real("reference", 2.0, "K", "Equilibrium temperature");
    p.real("length", 1.0, "m", "Conduction length");
    return p;
}
ConductiveLoss::ConductiveLoss(const Nexus::Parameters &p)
    : temperature_(p.input("temperature")), conductivity_(p.input("conductivity")),
      reference_(p.real("reference")) {
    const double length = p.real("length");
    if (length <= 0)
        throw std::runtime_error("Conduction length must be positive");
    inverse_length_squared_ = 1.0 / (length * length);
}
MFEM_HOST_DEVICE double ConductiveLoss::value(Nexus::Point x) const {
    return inverse_length_squared_ * x[conductivity_] * (x[temperature_] - reference_);
}
MFEM_HOST_DEVICE double ConductiveLoss::direction(Nexus::Point x, Nexus::Point dx) const {
    return inverse_length_squared_ * (x[conductivity_] * dx[temperature_] +
                                      dx[conductivity_] * (x[temperature_] - reference_));
}
