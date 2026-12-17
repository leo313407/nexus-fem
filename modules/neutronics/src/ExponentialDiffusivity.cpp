#include "nexus/neutronics/ExponentialDiffusivity.hpp"
#include "nexus/neutronics/exponential_feedback.hpp"
namespace Nexus::Neutronics {
Parameters ExponentialDiffusivity::validParams() {
    Parameters p;
    p.description("Exponential temperature feedback a(T)=a0 exp[b(T-T0)]")
     .requiredReal("base","m","Reference value").range("base",0.,1e300)
     .requiredReal("slope","1/K","Logarithmic temperature slope")
     .requiredReal("reference","K","Reference temperature").range("reference",1e-300,1e300)
     .input("temperature","temperature","K")
     .property("value","neutron_diffusivity","m");
    return p;
}
ExponentialDiffusivity::ExponentialDiffusivity(const Parameters& p)
 :temperature_(p.input("temperature")),base_(p.real("base")),slope_(p.real("slope")),reference_(p.real("reference")) {}
MFEM_HOST_DEVICE double ExponentialDiffusivity::value(Point x)const {
    return exponentialFeedback(base_,slope_,reference_,x[temperature_]);
}
MFEM_HOST_DEVICE double ExponentialDiffusivity::direction(Point x,Point dx)const {
    return value(x)*slope_*dx[temperature_];
}
}
