#include "SensibleEnthalpy.hpp"
#include <cmath>
#include <stdexcept>
namespace SimplifiedPWR {
Nexus::Parameters SensibleEnthalpy::validParams() {
    Nexus::Parameters p;
    return p.description("Integral of quadratic cp from a fixed reference temperature; pressure-independent sensible energy")
        .formulaRevision("1").phases({"solid","fluid"})
        .input("temperature","temperature","K").property("value","pwr_specific_energy","J/kg",false)
        .requiredReal("c0","J/(kg K)","Heat capacity constant coefficient")
        .requiredReal("c1","(J/(kg K))/K","Heat capacity linear coefficient")
        .requiredReal("c2","(J/(kg K))/K2","Heat capacity quadratic coefficient")
        .requiredReal("offset","K","Heat capacity polynomial temperature origin")
        .requiredReal("reference_temperature","K","Temperature at which sensible energy is zero")
        .requiredReal("minimum","K","Minimum field temperature")
        .requiredReal("maximum","K","Maximum field temperature");
}
SensibleEnthalpy::SensibleEnthalpy(const Nexus::Parameters& p)
    :temperature_(p.input("temperature")),c0_(p.real("c0")),c1_(p.real("c1")),c2_(p.real("c2")),
     offset_(p.real("offset")),reference_(p.real("reference_temperature")),
     minimum_(p.real("minimum")),maximum_(p.real("maximum")) {
    if(!(minimum_<maximum_)||reference_<minimum_||reference_>maximum_)
        throw std::runtime_error("Invalid SensibleEnthalpy temperature interval/reference");
}
MFEM_HOST_DEVICE double SensibleEnthalpy::value(Nexus::Point p) const {
    const double T=p[temperature_],theta=T-offset_,ref=reference_-offset_;
    // Factored primitive difference avoids cancellation near the reference.
    return T<minimum_||T>maximum_ ? NAN : (T-reference_)*
        (c0_+.5*c1_*(theta+ref)+(c2_/3)*(theta*theta+theta*ref+ref*ref));
}
MFEM_HOST_DEVICE double SensibleEnthalpy::direction(Nexus::Point p,Nexus::Point dp) const {
    const double theta=p[temperature_]-offset_;
    return (c0_+theta*(c1_+c2_*theta))*dp[temperature_];
}
}
