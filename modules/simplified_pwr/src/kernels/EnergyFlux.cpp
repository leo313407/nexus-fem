#include "EnergyFlux.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters EnergyFlux::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").description("Conservative product-energy flux using the same phase mass flux")
        .gradient("pressure","pressure","Pa").material("density","pwr_density","kg/m3")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12)
        .requiredReal("resistance","1/s","Constant momentum resistance").range("resistance",1e-30,1e30)
        .requiredReal("gravity","m/s2","Signed axial acceleration")
        .input("temperature","temperature","K").material("capacity","pwr_heat_capacity","J/(kg K)")
        .requiredReal("offset","K","Energy temperature origin")
        .gradient("temperature_gradient","temperature","K").material("conductivity","pwr_conductivity","W/(m K)");
}
EnergyFlux::EnergyFlux(const Nexus::Parameters& p) : pressure_(p.gradient("pressure")),density_(p.input("density")),
      porosity_(p.real("porosity")),resistance_(p.real("resistance")),gravity_(p.real("gravity")),temperature_(p.input("temperature")),capacity_(p.input("capacity")),offset_(p.real("offset")),gradient_(p.gradient("temperature_gradient")),conductivity_(p.input("conductivity")) {}
MFEM_HOST_DEVICE Nexus::PointVector EnergyFlux::value(Nexus::Point p) const {
    const double G=porosity_*porosity_/resistance_*(p[density_]*gravity_-p[pressure_][1]);
    const double energy=p[capacity_]*(p[temperature_]-offset_);
    auto q=porosity_*p[conductivity_]*p[gradient_];q[1]-=G*energy;return q;
}
MFEM_HOST_DEVICE Nexus::PointVector EnergyFlux::direction(Nexus::Point p,Nexus::Point dp) const {
    const double G=porosity_*porosity_/resistance_*(p[density_]*gravity_-p[pressure_][1]);
    const double dG=porosity_*porosity_/resistance_*(dp[density_]*gravity_-dp[pressure_][1]);
    const double theta=p[temperature_]-offset_,energy=p[capacity_]*theta;
    const double de=dp[capacity_]*theta+p[capacity_]*dp[temperature_];
    auto q=porosity_*(dp[conductivity_]*p[gradient_]+p[conductivity_]*dp[gradient_]);q[1]-=dG*energy+G*de;return q;
}
}
