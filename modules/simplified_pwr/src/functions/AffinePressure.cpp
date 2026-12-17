#include "AffinePressure.hpp"
namespace SimplifiedPWR {
Nexus::Parameters AffinePressure::validParams() {
    Nexus::Parameters p;return p.formulaRevision("1")
        .requiredReal("offset","Pa","Value at origin")
        .requiredReal("x_slope","Pa/m","Horizontal gradient")
        .requiredReal("z_slope","Pa/m","Axial gradient");
}
AffinePressure::AffinePressure(const Nexus::Parameters& p):offset_(p.real("offset")),x_(p.real("x_slope")),z_(p.real("z_slope")) {}
MFEM_HOST_DEVICE double AffinePressure::value(Nexus::FunctionPoint p) const {return offset_+x_*p[0]+z_*p[1];}
}
