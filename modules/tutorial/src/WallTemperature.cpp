#include "WallTemperature.hpp"
Nexus::Parameters WallTemperature::validParams() {
    Nexus::Parameters p;
    p.description("Prescribed linear wall temperature")
        .real("offset", 2., "K", "Temperature at x=0")
        .real("slope", 1., "K/m", "Spatial slope");
    return p;
}
WallTemperature::WallTemperature(const Nexus::Parameters &p)
    : offset_(p.real("offset")), slope_(p.real("slope")) {}
MFEM_HOST_DEVICE double WallTemperature::value(Nexus::FunctionPoint p) const {
    return offset_ + slope_ * p[0];
}
