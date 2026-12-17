#include "nexus/neutronics/ExponentialCrossSection.hpp"
#include "nexus/neutronics/exponential_feedback.hpp"
namespace Nexus::Neutronics {
Parameters ExponentialCrossSection::validParams() {
    Parameters p;
    p.description("Exponential temperature feedback a(T)=a0 exp[b(T-T0)]")
     .requiredReal("base","1/m","Reference value").range("base",0.,1e300)
     .requiredReal("slope","1/K","Logarithmic temperature slope")
     .requiredReal("reference","K","Reference temperature").range("reference",1e-300,1e300)
     .input("temperature","temperature","K")
     .property("value","macroscopic_cross_section","1/m");
    return p;
}
ExponentialCrossSection::ExponentialCrossSection(const Parameters& p)
 :temperature_(p.input("temperature")),base_(p.real("base")),slope_(p.real("slope")),reference_(p.real("reference")) {}
MFEM_HOST_DEVICE double ExponentialCrossSection::value(Point x)const {
    return exponentialFeedback(base_,slope_,reference_,x[temperature_]);
}
MFEM_HOST_DEVICE double ExponentialCrossSection::direction(Point x,Point dx)const {
    return value(x)*slope_*dx[temperature_];
}
}
