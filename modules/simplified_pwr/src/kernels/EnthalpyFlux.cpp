#include "EnthalpyFlux.hpp"
namespace SimplifiedPWR {
Nexus::Parameters EnthalpyFlux::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").description("Conduction minus phase mass flux times sensible enthalpy")
        .gradient("pressure","pressure","Pa").material("density","pwr_density","kg/m3")
        .gradient("temperature_gradient","temperature","K")
        .material("energy","pwr_specific_energy","J/kg")
        .material("conductivity","pwr_conductivity","W/(m K)")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12)
        .requiredReal("resistance","1/s","Constant momentum resistance").range("resistance",1e-30,1e30)
        .requiredReal("gravity","m/s2","Signed axial acceleration");
}
EnthalpyFlux::EnthalpyFlux(const Nexus::Parameters& p)
    :pressure_(p.gradient("pressure")),gradient_(p.gradient("temperature_gradient")),
     density_(p.input("density")),energy_(p.input("energy")),conductivity_(p.input("conductivity")),
     porosity_(p.real("porosity")),resistance_(p.real("resistance")),gravity_(p.real("gravity")) {}
MFEM_HOST_DEVICE Nexus::PointVector EnthalpyFlux::value(Nexus::Point p) const {
    const double G=porosity_*porosity_/resistance_*(p[density_]*gravity_-p[pressure_][1]);
    auto q=porosity_*p[conductivity_]*p[gradient_];q[1]-=G*p[energy_];return q;
}
MFEM_HOST_DEVICE Nexus::PointVector EnthalpyFlux::direction(Nexus::Point p,Nexus::Point dp) const {
    const double G=porosity_*porosity_/resistance_*(p[density_]*gravity_-p[pressure_][1]);
    const double dG=porosity_*porosity_/resistance_*(dp[density_]*gravity_-dp[pressure_][1]);
    auto q=porosity_*(dp[conductivity_]*p[gradient_]+p[conductivity_]*dp[gradient_]);
    q[1]-=dG*p[energy_]+G*dp[energy_];return q;
}
}
