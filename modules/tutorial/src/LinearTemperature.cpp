#include "LinearTemperature.hpp"
Nexus::Parameters LinearTemperature::validParams() {
    Nexus::Parameters p;
    return p.description("Prescribed T(x,t) = offset + slope*x + rate*t")
        .real("offset", 2., "K", "Temperature at the origin")
        .real("slope", 1., "K/m", "Spatial slope")
        .real("rate", 0., "K/s", "Time rate");
}
LinearTemperature::LinearTemperature(const Nexus::Parameters &p)
    : offset_(p.real("offset")), slope_(p.real("slope")), rate_(p.real("rate")) {}
MFEM_HOST_DEVICE double LinearTemperature::value(Nexus::FunctionPoint p) const {
    return offset_ + slope_ * p[0] + rate_ * p.time;
}
