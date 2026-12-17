#include "Absorption.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters Absorption::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("pwr_absorption times neutron flux")
        .input("flux","neutron_flux","1/(m2 s)").material("section","pwr_absorption","1/m");
}
Absorption::Absorption(const Nexus::Parameters& p) : flux_(p.input("flux")),section_(p.input("section")) {}
MFEM_HOST_DEVICE double Absorption::value(Nexus::Point p) const {
    return p[section_]*p[flux_];
}
MFEM_HOST_DEVICE double Absorption::direction(Nexus::Point p,Nexus::Point dp) const {
    return dp[section_]*p[flux_]+p[section_]*dp[flux_];
}
}
