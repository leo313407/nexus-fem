#include "Conductivity.hpp"
#include <stdexcept>

Nexus::Parameters Conductivity::validParams() {
    Nexus::Parameters parameters;
    parameters.description("k(T,p) = k0 [1+a(T-T0)] [1+b(p-p0)]");
    parameters.input("temperature", "temperature", "K");
    parameters.input("pressure", "pressure", "Pa");
    parameters.property("conductivity", "thermal_conductivity", "W/(m K)", true);
    parameters.real("k0", 2.0, "W/(m K)", "Reference conductivity");
    parameters.real("a", 0.2, "1/K", "Temperature slope");
    parameters.real("b", 0.1, "1/Pa", "Pressure slope");
    parameters.real("T0", 1.0, "K", "Reference temperature");
    parameters.real("p0", 2.0, "Pa", "Reference pressure");
    return parameters;
}

Conductivity::Conductivity(const Nexus::Parameters &parameters)
    : temperature_(parameters.input("temperature")), pressure_(parameters.input("pressure")),
      k0_(parameters.real("k0")), a_(parameters.real("a")), b_(parameters.real("b")),
      T0_(parameters.real("T0")), p0_(parameters.real("p0")) {
    if (k0_ <= 0)
        throw std::runtime_error("Reference conductivity must be positive");
}

MFEM_HOST_DEVICE double Conductivity::value(Nexus::Point state) const {
    return k0_ * (1 + a_ * (state[temperature_] - T0_)) * (1 + b_ * (state[pressure_] - p0_));
}

MFEM_HOST_DEVICE double Conductivity::direction(Nexus::Point state, Nexus::Point delta) const {
    return k0_ * a_ * (1 + b_ * (state[pressure_] - p0_)) * delta[temperature_] +
           k0_ * b_ * (1 + a_ * (state[temperature_] - T0_)) * delta[pressure_];
}
