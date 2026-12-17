#include "ExampleHeatCapacity.hpp"
#include <stdexcept>
namespace Nexus::ApplicationMaterials {
Parameters ExampleHeatCapacity::validParams() {
    Parameters p;
    return p.description("Historical two-dimensional validation material").formulaRevision("2")
        .requiredReal("formula","1","Legacy application model selector").range("formula",1,4)
        .input("temperature_celsius","temperature_celsius","C")
        .property("specific_heat_capacity","specific_heat_capacity","J/(kg K)",true);
}
ExampleHeatCapacity::ExampleHeatCapacity(const Parameters& p):formula_(int(p.real("formula"))),temperature_(p.input("temperature_celsius")) {
    if(formula_!=p.real("formula"))throw std::runtime_error("Temporary material formula must be an integer");
}
MFEM_HOST_DEVICE double ExampleHeatCapacity::value(Point p) const {
    const double t=p[temperature_];
    if(formula_==1)return 304.38+0.0251*t-6.e6/((t+273.15)*(t+273.15));
    if(formula_==2)return 286.5+0.1*t;
    return formula_==3?4200.:5000.;
}
MFEM_HOST_DEVICE double ExampleHeatCapacity::direction(Point p,Point dp) const {
    const double t=p[temperature_],dt=dp[temperature_];
    if(formula_==1)return (0.0251+12.e6/((t+273.15)*(t+273.15)*(t+273.15)))*dt;
    return formula_==2?0.1*dt:0.;
}
}
