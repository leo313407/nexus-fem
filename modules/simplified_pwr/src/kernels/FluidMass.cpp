#include "FluidMass.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters FluidMass::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("Fluid bulk mass epsilon rho; also a cross-field storage in the pressure row")
        .material("density","pwr_density","kg/m3")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12);
}
FluidMass::FluidMass(const Nexus::Parameters& p) : density_(p.input("density")),porosity_(p.real("porosity")) {}
MFEM_HOST_DEVICE double FluidMass::value(Nexus::Point p) const {
    return porosity_*p[density_];
}
MFEM_HOST_DEVICE double FluidMass::direction(Nexus::Point p,Nexus::Point dp) const {
    return porosity_*dp[density_];
}
}
