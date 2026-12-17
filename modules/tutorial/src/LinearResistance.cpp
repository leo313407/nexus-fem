#include "LinearResistance.hpp"
namespace Nexus::Tutorial {
Parameters LinearResistance::validParams() {
    Parameters p;
    p.description("Darcy resistance r(T)=r0[1+alpha(T-T0)]")
        .real("resistance", 1., "Pa s/m2", "Reference resistance")
        .real("temperature_coefficient", 0., "1/K", "Temperature slope")
        .real("reference_temperature", 0., "K", "Reference temperature")
        .input("temperature", "temperature", "K")
        .property("resistance", "hydraulic_resistance", "Pa s/m2");
    return p;
}
LinearResistance::LinearResistance(const Parameters &p)
    : temperature_(p.input("temperature")), base_(p.real("resistance")),
      slope_(p.real("temperature_coefficient")), reference_(p.real("reference_temperature")) {}
MFEM_HOST_DEVICE double LinearResistance::value(Point p) const {
    return base_ * (1 + slope_ * (p[temperature_] - reference_));
}
MFEM_HOST_DEVICE double LinearResistance::direction(Point, Point dp) const {
    return base_ * slope_ * dp[temperature_];
}
} // namespace Nexus::Tutorial
