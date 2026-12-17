#include "NeutronDiffusivity.hpp"
#include <cmath>
#include <stdexcept>
namespace SimplifiedPWR {
Nexus::Parameters NeutronDiffusivity::validParams() {
    Nexus::Parameters p;
    return p.description("Two-temperature affine pwr_diffusivity, with explicit temperature origin and intervals")
        .formulaRevision("1")
        .input("solid_temperature","temperature","K").input("fluid_temperature","temperature","K")
        .property("value","pwr_diffusivity","m",true)
        .requiredReal("c0","m","Constant coefficient")
        .requiredReal("solid_slope","(m)/K","Solid temperature slope")
        .requiredReal("fluid_slope","(m)/K","Fluid temperature slope")
        .requiredReal("offset","K","Temperature origin")
        .requiredReal("solid_minimum","K","Minimum solid field temperature")
        .requiredReal("solid_maximum","K","Maximum solid field temperature")
        .requiredReal("fluid_minimum","K","Minimum fluid field temperature")
        .requiredReal("fluid_maximum","K","Maximum fluid field temperature");
}
NeutronDiffusivity::NeutronDiffusivity(const Nexus::Parameters& p)
    :solid_(p.input("solid_temperature")),fluid_(p.input("fluid_temperature")),c0_(p.real("c0")),
     solid_slope_(p.real("solid_slope")),fluid_slope_(p.real("fluid_slope")),offset_(p.real("offset")),
     s_min_(p.real("solid_minimum")),s_max_(p.real("solid_maximum")),
     f_min_(p.real("fluid_minimum")),f_max_(p.real("fluid_maximum")) {
    if(!(s_min_<s_max_&&f_min_<f_max_))throw std::runtime_error("Invalid NeutronDiffusivity temperature interval");
}
MFEM_HOST_DEVICE double NeutronDiffusivity::value(Nexus::Point p) const {
    const double Ts=p[solid_],Tf=p[fluid_];
    return Ts<s_min_||Ts>s_max_||Tf<f_min_||Tf>f_max_ ? NAN :
        c0_+solid_slope_*(Ts-offset_)+fluid_slope_*(Tf-offset_);
}
MFEM_HOST_DEVICE double NeutronDiffusivity::direction(Nexus::Point,Nexus::Point dp) const {
    return solid_slope_*dp[solid_]+fluid_slope_*dp[fluid_];
}
}
