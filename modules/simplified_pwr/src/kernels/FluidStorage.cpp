#include "FluidStorage.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters FluidStorage::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("Fluid product storage epsilon rho cp (T-offset)")
        .input("temperature","temperature","K").material("capacity","pwr_heat_capacity","J/(kg K)")
        .material("density","pwr_density","kg/m3")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12)
        .requiredReal("offset","K","Storage temperature origin");
}
FluidStorage::FluidStorage(const Nexus::Parameters& p) : temperature_(p.input("temperature")),capacity_(p.input("capacity")),density_(p.input("density")),
      porosity_(p.real("porosity")),offset_(p.real("offset")) {}
MFEM_HOST_DEVICE double FluidStorage::value(Nexus::Point p) const {
    return porosity_*p[density_]*p[capacity_]*(p[temperature_]-offset_);
}
MFEM_HOST_DEVICE double FluidStorage::direction(Nexus::Point p,Nexus::Point dp) const {
    return porosity_*((dp[density_]*p[capacity_]+p[density_]*dp[capacity_])*(p[temperature_]-offset_)+p[density_]*p[capacity_]*dp[temperature_]);
}
}
