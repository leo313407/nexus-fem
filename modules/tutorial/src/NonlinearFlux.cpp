#include "NonlinearFlux.hpp"
Nexus::Parameters NonlinearFlux::validParams() {
    Nexus::Parameters p;
    return p.description("Fourier flux using a material and the temperature gradient")
        .affine()
        .gradient("temperature", "temperature", "K")
        .material("conductivity", "thermal_conductivity", "W/(m K)");
}
NonlinearFlux::NonlinearFlux(const Nexus::Parameters &p)
    : gradient_(p.gradient("temperature")), conductivity_(p.input("conductivity")) {}
MFEM_HOST_DEVICE Nexus::PointVector NonlinearFlux::value(Nexus::Point p) const {
    return p[conductivity_] * p[gradient_];
}
MFEM_HOST_DEVICE Nexus::PointVector NonlinearFlux::direction(Nexus::Point p,
                                                             Nexus::Point dp) const {
    return dp[conductivity_] * p[gradient_] + p[conductivity_] * dp[gradient_];
}
