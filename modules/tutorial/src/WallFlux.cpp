#include "WallFlux.hpp"
Nexus::Parameters WallFlux::validParams() {
    Nexus::Parameters p;
    return p.real("flux", 2.0, "W/m2", "Prescribed boundary coefficient");
}
WallFlux::WallFlux(const Nexus::Parameters &p) : value_(p.real("flux")) {}
MFEM_HOST_DEVICE double WallFlux::value(Nexus::FunctionPoint) const {
    return value_;
}
