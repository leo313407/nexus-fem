#include "SolidSensibleStorage.hpp"
namespace SimplifiedPWR {
Nexus::Parameters SolidSensibleStorage::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("Fixed-density solid sensible storage; mechanical work neglected")
        .material("energy","pwr_specific_energy","J/kg")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12)
        .requiredReal("solid_density","kg/m3","Constant solid density").range("solid_density",1e-30,1e30);
}
SolidSensibleStorage::SolidSensibleStorage(const Nexus::Parameters& p)
    :energy_(p.input("energy")),factor_((1-p.real("porosity"))*p.real("solid_density")) {}
MFEM_HOST_DEVICE double SolidSensibleStorage::value(Nexus::Point p) const {return factor_*p[energy_];}
MFEM_HOST_DEVICE double SolidSensibleStorage::direction(Nexus::Point,Nexus::Point dp) const {return factor_*dp[energy_];}
}
