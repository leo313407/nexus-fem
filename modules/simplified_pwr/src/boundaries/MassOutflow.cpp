#include "MassOutflow.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters MassOutflow::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("Axial mass flux G = epsilon^2/W (rho g - p_z)")
        .gradient("pressure","pressure","Pa").material("density","pwr_density","kg/m3")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12)
        .requiredReal("resistance","1/s","Constant momentum resistance").range("resistance",1e-30,1e30)
        .requiredReal("gravity","m/s2","Signed axial acceleration");
}
MassOutflow::MassOutflow(const Nexus::Parameters& p) : pressure_(p.gradient("pressure")),density_(p.input("density")),
      porosity_(p.real("porosity")),resistance_(p.real("resistance")),gravity_(p.real("gravity")) {}
MFEM_HOST_DEVICE Nexus::PointVector MassOutflow::value(Nexus::Point p) const {
    Nexus::PointVector q; q.dimension=pressure_.dimension;
    q[1]=1*porosity_*porosity_/resistance_*(p[density_]*gravity_-p[pressure_][1]);return q;
}
MFEM_HOST_DEVICE Nexus::PointVector MassOutflow::direction(Nexus::Point p,Nexus::Point dp) const {
    Nexus::PointVector q; q.dimension=pressure_.dimension;
    q[1]=1*porosity_*porosity_/resistance_*(dp[density_]*gravity_-dp[pressure_][1]);return q;
}
}
