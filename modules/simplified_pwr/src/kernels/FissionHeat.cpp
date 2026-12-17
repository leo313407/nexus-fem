#include "FissionHeat.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters FissionHeat::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("Effective solid fission heating (1-epsilon) Ef/nu F phi")
        .input("flux","neutron_flux","1/(m2 s)").material("production","pwr_production","1/m")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12)
        .requiredReal("energy_per_fission","J","Effective deposited fission energy").range("energy_per_fission",1e-30,1e30)
        .requiredReal("neutron_yield","1","Effective neutrons per fission").range("neutron_yield",1e-30,1e30);
}
FissionHeat::FissionHeat(const Nexus::Parameters& p) : flux_(p.input("flux")),production_(p.input("production")),
      factor_((1-p.real("porosity"))*p.real("energy_per_fission")/p.real("neutron_yield")) {}
MFEM_HOST_DEVICE double FissionHeat::value(Nexus::Point p) const {
    return factor_*p[production_]*p[flux_];
}
MFEM_HOST_DEVICE double FissionHeat::direction(Nexus::Point p,Nexus::Point dp) const {
    return factor_*(dp[production_]*p[flux_]+p[production_]*dp[flux_]);
}
}
