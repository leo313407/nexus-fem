#include "Density.hpp"
#include <cmath>
#include <stdexcept>
namespace SimplifiedPWR {
Nexus::Parameters Density::validParams() {
    Nexus::Parameters p;
    return p.description("Quadratic pwr_density; theta = T - offset, explicit mathematical temperature interval")
        .formulaRevision("1").phases({"solid","fluid"})
        .input("temperature","temperature","K").property("value","pwr_density","kg/m3",true)
        .requiredReal("c0","kg/m3","Constant coefficient")
        .requiredReal("c1","(kg/m3)/K","Linear coefficient")
        .requiredReal("c2","(kg/m3)/K2","Quadratic coefficient")
        .requiredReal("offset","K","Temperature origin")
        .requiredReal("minimum","K","Minimum field temperature")
        .requiredReal("maximum","K","Maximum field temperature");
}
Density::Density(const Nexus::Parameters& p)
    :temperature_(p.input("temperature")),c0_(p.real("c0")),c1_(p.real("c1")),c2_(p.real("c2")),
     offset_(p.real("offset")),minimum_(p.real("minimum")),maximum_(p.real("maximum")) {
    if(!(minimum_<maximum_))throw std::runtime_error("Invalid Density temperature interval");
}
MFEM_HOST_DEVICE double Density::value(Nexus::Point p) const {
    const double T=p[temperature_],theta=T-offset_;
    return T<minimum_||T>maximum_ ? NAN : c0_+theta*(c1_+c2_*theta);
}
MFEM_HOST_DEVICE double Density::direction(Nexus::Point p,Nexus::Point dp) const {
    return (c1_+2*c2_*(p[temperature_]-offset_))*dp[temperature_];
}
}
