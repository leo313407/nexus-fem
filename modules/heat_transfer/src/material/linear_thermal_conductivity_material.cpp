#include "nexus/heat_transfer/material/linear_thermal_conductivity_material.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>
namespace Nexus::HeatTransfer {
Parameters LinearConductivity::validParams() {
    const double limit=std::numeric_limits<double>::max();
    Parameters p;
    p.description("k(T) = k0 [1 + alpha (T - T0)]").formulaRevision("2")
     .requiredReal("reference_value","W/(m K)","Reference conductivity")
     .requiredReal("reference_temperature","K","Reference temperature")
     .requiredReal("temperature_coefficient","1/K","Relative temperature slope")
     .real("temperature_min",-limit,"K","Minimum valid temperature")
     .real("temperature_max",limit,"K","Maximum valid temperature")
     .input("temperature","temperature","K")
     .property("conductivity","thermal_conductivity","W/(m K)",true);
    return p;
}
LinearConductivity::LinearConductivity(const Parameters& p)
 : temperature_(p.input("temperature")),reference_(p.real("reference_value")),
   temperature0_(p.real("reference_temperature")),slope_(reference_*p.real("temperature_coefficient")),
   minimum_(p.real("temperature_min")),maximum_(p.real("temperature_max")) {
    if(reference_<=0 || minimum_>=temperature0_ || maximum_<=temperature0_ || !std::isfinite(slope_))
        throw std::runtime_error("Invalid conductivity or temperature reference outside provider range");
}
MFEM_HOST_DEVICE double LinearConductivity::value(Point p) const {
    const double t=p[temperature_];
    return t>=minimum_&&t<=maximum_ ? reference_+slope_*(t-temperature0_) : NAN;
}
MFEM_HOST_DEVICE double LinearConductivity::direction(Point,Point dp) const { return slope_*dp[temperature_]; }
}
