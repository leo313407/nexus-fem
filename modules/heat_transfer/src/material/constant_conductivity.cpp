#include "nexus/heat_transfer/material/constant_conductivity.hpp"
#include <stdexcept>
namespace Nexus::HeatTransfer {
Parameters ConstantConductivity::validParams() {
    Parameters p;
    return p.requiredReal("value","W/(m K)","Positive conductivity")
            .property("conductivity","thermal_conductivity","W/(m K)",true);
}
ConstantConductivity::ConstantConductivity(const Parameters& p):value_(p.real("value")) {
    if(value_<=0)throw std::runtime_error("Conductivity must be positive");
}
MFEM_HOST_DEVICE double ConstantConductivity::value(Point) const { return value_; }
MFEM_HOST_DEVICE double ConstantConductivity::direction(Point,Point) const { return 0; }
}
