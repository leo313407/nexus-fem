#include "Exchange.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters Exchange::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("Paired volumetric exchange alpha A (T-T_other)")
        .input("temperature","temperature","K").input("other","temperature","K")
        .requiredReal("alpha","W/(m2 K)","Interface transfer coefficient").range("alpha",1e-30,1e30)
        .requiredReal("area_density","1/m","Contact area per bulk volume").range("area_density",1e-30,1e30);
}
Exchange::Exchange(const Nexus::Parameters& p) : temperature_(p.input("temperature")),other_(p.input("other")),coefficient_(p.real("alpha")*p.real("area_density")) {}
MFEM_HOST_DEVICE double Exchange::value(Nexus::Point p) const {
    return coefficient_*(p[temperature_]-p[other_]);
}
MFEM_HOST_DEVICE double Exchange::direction(Nexus::Point p,Nexus::Point dp) const {
    return coefficient_*(dp[temperature_]-dp[other_]);
}
}
