#include "AxialVelocity.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters AxialVelocity::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").description("Phase axial velocity, derived from pressure gradient and density")
        .gradient("pressure","pressure","Pa").material("density","pwr_density","kg/m3")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12)
        .requiredReal("resistance","1/s","Constant momentum resistance").range("resistance",1e-30,1e30)
        .requiredReal("gravity","m/s2","Signed axial acceleration");
}
AxialVelocity::AxialVelocity(const Nexus::Parameters& p) : pressure_(p.gradient("pressure")),density_(p.input("density")),
      porosity_(p.real("porosity")),resistance_(p.real("resistance")),gravity_(p.real("gravity")) {}
MFEM_HOST_DEVICE double AxialVelocity::value(Nexus::Point p) const {
    return porosity_/resistance_*(gravity_-p[pressure_][1]/p[density_]);
}
MFEM_HOST_DEVICE double AxialVelocity::direction(Nexus::Point p,Nexus::Point dp) const {
    return porosity_/resistance_*(-dp[pressure_][1]/p[density_]+p[pressure_][1]*dp[density_]/(p[density_]*p[density_]));
}
}
