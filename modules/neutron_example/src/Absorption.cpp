#include "Absorption.hpp"
Nexus::Parameters Absorption::validParams() {
    Nexus::Parameters p;
    p.description("Absorption loss Sigma(T) phi in the neutron balance")
        .input("flux", "neutron_flux", "1/(m2 s)")
        .material("section", "macroscopic_cross_section", "1/m");
    return p;
}
Absorption::Absorption(const Nexus::Parameters &p)
    : flux_(p.input("flux")), section_(p.input("section")) {}
MFEM_HOST_DEVICE double Absorption::value(Nexus::Point x) const {
    return x[section_] * x[flux_];
}
MFEM_HOST_DEVICE double Absorption::direction(Nexus::Point x, Nexus::Point dx) const {
    return dx[section_] * x[flux_] + x[section_] * dx[flux_];
}
