#include "AffineTemperature.hpp"
namespace SimplifiedPWR {
Nexus::Parameters AffineTemperature::validParams() {
    Nexus::Parameters p;return p.formulaRevision("1")
        .requiredReal("offset","K","Value at origin")
        .requiredReal("x_slope","K/m","Horizontal gradient")
        .requiredReal("z_slope","K/m","Axial gradient");
}
AffineTemperature::AffineTemperature(const Nexus::Parameters& p):offset_(p.real("offset")),x_(p.real("x_slope")),z_(p.real("z_slope")) {}
MFEM_HOST_DEVICE double AffineTemperature::value(Nexus::FunctionPoint p) const {return offset_+x_*p[0]+z_*p[1];}
}
