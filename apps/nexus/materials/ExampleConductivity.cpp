#include "ExampleConductivity.hpp"
#include <stdexcept>
namespace Nexus::ApplicationMaterials {
Parameters ExampleConductivity::validParams() {
    Parameters p;
    return p.description("Historical two-dimensional validation material").formulaRevision("2")
        .requiredReal("formula","1","Legacy application model selector").range("formula",1,4)
        .input("temperature_celsius","temperature_celsius","C")
        .property("thermal_conductivity","thermal_conductivity","W/(m K)",true);
}
ExampleConductivity::ExampleConductivity(const Parameters& p):formula_(int(p.real("formula"))),temperature_(p.input("temperature_celsius")) {
    if(formula_!=p.real("formula"))throw std::runtime_error("Temporary material formula must be an integer");
}
MFEM_HOST_DEVICE double ExampleConductivity::value(Point p) const {
    const double t=p[temperature_];
    if(formula_==1)return 1./(0.0238*t+11.8)+8.775e-13*t*t*t;
    if(formula_==2)return 7.73e-2+3.15e-4*t-2.87e-7*t*t+1.552e-10*t*t*t;
    return 0.6;
}
MFEM_HOST_DEVICE double ExampleConductivity::direction(Point p,Point dp) const {
    const double t=p[temperature_],dt=dp[temperature_];
    if(formula_==1)return (-0.0238/((0.0238*t+11.8)*(0.0238*t+11.8))+3.*8.775e-13*t*t)*dt;
    return formula_==2?(3.15e-4-2.*2.87e-7*t+3.*1.552e-10*t*t)*dt:0.;
}
}
