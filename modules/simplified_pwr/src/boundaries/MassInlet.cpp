#include "MassInlet.hpp"
#include <stdexcept>
namespace SimplifiedPWR {
Nexus::Parameters MassInlet::validParams() {
    Nexus::Parameters p;return p.formulaRevision("1").affine().material("density","pwr_density","kg/m3")
        .requiredReal("porosity","1","Void fraction").range("porosity",1e-12,1-1e-12)
        .requiredReal("speed","m/s","Positive inlet phase speed").range("speed",1e-30,1e30);
}
MassInlet::MassInlet(const Nexus::Parameters& p):density_(p.input("density")),porosity_(p.real("porosity")),speed_(p.real("speed")) {
    if(p.dimension()!=2)throw std::runtime_error("SimplifiedPWR axial boundary requires a two-dimensional problem");
}
MFEM_HOST_DEVICE Nexus::PointVector MassInlet::value(Nexus::Point p) const { Nexus::PointVector q;q.dimension=2;q[1]=porosity_*speed_*p[density_];return q; }
MFEM_HOST_DEVICE Nexus::PointVector MassInlet::direction(Nexus::Point p,Nexus::Point dp) const { Nexus::PointVector q;q.dimension=2;q[1]=porosity_*speed_*dp[density_];return q; }
}
