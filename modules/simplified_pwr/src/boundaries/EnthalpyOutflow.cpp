#include "EnthalpyOutflow.hpp"
#include <cmath>
namespace SimplifiedPWR {
Nexus::Parameters EnthalpyOutflow::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").description("Axial outward phase mass flux times sensible enthalpy")
        .gradient("pressure","pressure","Pa").material("density","pwr_density","kg/m3")
        .material("energy","pwr_specific_energy","J/kg")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12)
        .requiredReal("resistance","1/s","Constant momentum resistance").range("resistance",1e-30,1e30)
        .requiredReal("gravity","m/s2","Signed axial acceleration");
}
EnthalpyOutflow::EnthalpyOutflow(const Nexus::Parameters& p)
    :pressure_(p.gradient("pressure")),density_(p.input("density")),energy_(p.input("energy")),
     porosity_(p.real("porosity")),resistance_(p.real("resistance")),gravity_(p.real("gravity")) {}
MFEM_HOST_DEVICE Nexus::PointVector EnthalpyOutflow::value(Nexus::Point p) const {
    const double G=porosity_*porosity_/resistance_*(p[density_]*gravity_-p[pressure_][1]);
    Nexus::PointVector q;q.dimension=pressure_.dimension;q[1]=G<0?NAN:G*p[energy_];return q;
}
MFEM_HOST_DEVICE Nexus::PointVector EnthalpyOutflow::direction(Nexus::Point p,Nexus::Point dp) const {
    const double G=porosity_*porosity_/resistance_*(p[density_]*gravity_-p[pressure_][1]);
    const double dG=porosity_*porosity_/resistance_*(dp[density_]*gravity_-dp[pressure_][1]);
    Nexus::PointVector q;q.dimension=pressure_.dimension;q[1]=dG*p[energy_]+G*dp[energy_];return q;
}
}
