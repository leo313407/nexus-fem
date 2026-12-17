#include "Conductivity.hpp"
#include <cmath>
#include <stdexcept>
namespace SimplifiedPWR {
Nexus::Parameters Conductivity::validParams() {
    Nexus::Parameters p;
    return p.description("Quadratic pwr_conductivity; theta = T - offset, explicit mathematical temperature interval")
        .formulaRevision("1").phases({"solid","fluid"})
        .input("temperature","temperature","K").property("value","pwr_conductivity","W/(m K)",true)
        .requiredReal("c0","W/(m K)","Constant coefficient")
        .requiredReal("c1","(W/(m K))/K","Linear coefficient")
        .requiredReal("c2","(W/(m K))/K2","Quadratic coefficient")
        .requiredReal("offset","K","Temperature origin")
        .requiredReal("minimum","K","Minimum field temperature")
        .requiredReal("maximum","K","Maximum field temperature");
}
Conductivity::Conductivity(const Nexus::Parameters& p)
    :temperature_(p.input("temperature")),c0_(p.real("c0")),c1_(p.real("c1")),c2_(p.real("c2")),
     offset_(p.real("offset")),minimum_(p.real("minimum")),maximum_(p.real("maximum")) {
    if(!(minimum_<maximum_))throw std::runtime_error("Invalid Conductivity temperature interval");
}
MFEM_HOST_DEVICE double Conductivity::value(Nexus::Point p) const {
    const double T=p[temperature_],theta=T-offset_;
    return T<minimum_||T>maximum_ ? NAN : c0_+theta*(c1_+c2_*theta);
}
MFEM_HOST_DEVICE double Conductivity::direction(Nexus::Point p,Nexus::Point dp) const {
    return (c1_+2*c2_*(p[temperature_]-offset_))*dp[temperature_];
}
}
