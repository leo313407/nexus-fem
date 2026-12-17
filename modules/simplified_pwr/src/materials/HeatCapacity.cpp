#include "HeatCapacity.hpp"
#include <cmath>
#include <stdexcept>
namespace SimplifiedPWR {
Nexus::Parameters HeatCapacity::validParams() {
    Nexus::Parameters p;
    return p.description("Quadratic pwr_heat_capacity; theta = T - offset, explicit mathematical temperature interval")
        .formulaRevision("1").phases({"solid","fluid"})
        .input("temperature","temperature","K").property("value","pwr_heat_capacity","J/(kg K)",true)
        .requiredReal("c0","J/(kg K)","Constant coefficient")
        .requiredReal("c1","(J/(kg K))/K","Linear coefficient")
        .requiredReal("c2","(J/(kg K))/K2","Quadratic coefficient")
        .requiredReal("offset","K","Temperature origin")
        .requiredReal("minimum","K","Minimum field temperature")
        .requiredReal("maximum","K","Maximum field temperature");
}
HeatCapacity::HeatCapacity(const Nexus::Parameters& p)
    :temperature_(p.input("temperature")),c0_(p.real("c0")),c1_(p.real("c1")),c2_(p.real("c2")),
     offset_(p.real("offset")),minimum_(p.real("minimum")),maximum_(p.real("maximum")) {
    if(!(minimum_<maximum_))throw std::runtime_error("Invalid HeatCapacity temperature interval");
}
MFEM_HOST_DEVICE double HeatCapacity::value(Nexus::Point p) const {
    const double T=p[temperature_],theta=T-offset_;
    return T<minimum_||T>maximum_ ? NAN : c0_+theta*(c1_+c2_*theta);
}
MFEM_HOST_DEVICE double HeatCapacity::direction(Nexus::Point p,Nexus::Point dp) const {
    return (c1_+2*c2_*(p[temperature_]-offset_))*dp[temperature_];
}
}
