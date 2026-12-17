#include "TopTemperature.hpp"
#include <cmath>
#include <stdexcept>
namespace SimplifiedPWR {
Nexus::Parameters TopTemperature::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("2").description("Smooth prescribed temperature offset + amplitude sin^2(pi coordinate/length)")
        .requiredReal("offset","K","Corner temperature")
        .requiredReal("amplitude","K","Center temperature increment")
        .requiredReal("length","m","Profile length").range("length",1e-30,1e30)
        .real("axis",0.,"1","Coordinate index in the two-dimensional model").range("axis",0.,1.);
}
TopTemperature::TopTemperature(const Nexus::Parameters& p)
    :offset_(p.real("offset")),amplitude_(p.real("amplitude")),length_(p.real("length")),axis_(int(p.real("axis"))) {
    if(axis_!=p.real("axis"))throw std::runtime_error("Profile axis must be an integer");
}
MFEM_HOST_DEVICE double TopTemperature::value(Nexus::FunctionPoint p) const {
    const double s=sin(3.14159265358979323846*p[axis_]/length_);
    return offset_+amplitude_*s*s;
}
}
