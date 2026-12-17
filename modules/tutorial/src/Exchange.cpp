#include "Exchange.hpp"

Nexus::Parameters Exchange::validParams() {
    Nexus::Parameters p;
    p.description("Paired volumetric energy exchange h * (T - T_other)");
    p.input("temperature", "temperature", "K");
    p.input("other", "temperature", "K");
    p.real("coefficient", 1., "W/(m3 K)", "Positive exchange coefficient");
    return p;
}
Exchange::Exchange(const Nexus::Parameters &p)
    : temperature_(p.input("temperature")), other_(p.input("other")),
      coefficient_(p.real("coefficient")) {
    if (!(coefficient_ > 0.))
        throw std::runtime_error("Exchange coefficient must be positive");
}
MFEM_HOST_DEVICE double Exchange::value(Nexus::Point p) const {
    return coefficient_ * (p[temperature_] - p[other_]);
}
MFEM_HOST_DEVICE double Exchange::direction(Nexus::Point, Nexus::Point dp) const {
    return coefficient_ * (dp[temperature_] - dp[other_]);
}
