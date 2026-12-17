#include "FluidEnthalpyStorage.hpp"
namespace SimplifiedPWR {
Nexus::Parameters FluidEnthalpyStorage::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("Fluid enthalpy storage epsilon rho h; near-isobaric approximation")
        .material("density","pwr_density","kg/m3").material("energy","pwr_specific_energy","J/kg")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12);
}
FluidEnthalpyStorage::FluidEnthalpyStorage(const Nexus::Parameters& p)
    :density_(p.input("density")),energy_(p.input("energy")),porosity_(p.real("porosity")) {}
MFEM_HOST_DEVICE double FluidEnthalpyStorage::value(Nexus::Point p) const {return porosity_*p[density_]*p[energy_];}
MFEM_HOST_DEVICE double FluidEnthalpyStorage::direction(Nexus::Point p,Nexus::Point dp) const {
    return porosity_*(dp[density_]*p[energy_]+p[density_]*dp[energy_]);
}
}
