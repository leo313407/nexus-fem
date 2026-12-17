#include "Production.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters Production::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("pwr_production times neutron flux")
        .input("flux","neutron_flux","1/(m2 s)").material("section","pwr_production","1/m");
}
Production::Production(const Nexus::Parameters& p) : flux_(p.input("flux")),section_(p.input("section")) {}
MFEM_HOST_DEVICE double Production::value(Nexus::Point p) const {
    return p[section_]*p[flux_];
}
MFEM_HOST_DEVICE double Production::direction(Nexus::Point p,Nexus::Point dp) const {
    return dp[section_]*p[flux_]+p[section_]*dp[flux_];
}
}
