#include "SolidStorage.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters SolidStorage::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("Solid product storage (1-epsilon) rho_s cp_s (T-offset)")
        .input("temperature","temperature","K").material("capacity","pwr_heat_capacity","J/(kg K)")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12)
        .requiredReal("solid_density","kg/m3","Constant solid density").range("solid_density",1e-30,1e30)
        .requiredReal("offset","K","Storage temperature origin");
}
SolidStorage::SolidStorage(const Nexus::Parameters& p) : temperature_(p.input("temperature")),capacity_(p.input("capacity")),
      factor_((1-p.real("porosity"))*p.real("solid_density")),offset_(p.real("offset")) {}
MFEM_HOST_DEVICE double SolidStorage::value(Nexus::Point p) const {
    return factor_*p[capacity_]*(p[temperature_]-offset_);
}
MFEM_HOST_DEVICE double SolidStorage::direction(Nexus::Point p,Nexus::Point dp) const {
    return factor_*(dp[capacity_]*(p[temperature_]-offset_)+p[capacity_]*dp[temperature_]);
}
}
