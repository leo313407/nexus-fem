#include "ExampleHeatSource.hpp"
#include <stdexcept>
namespace Nexus::ApplicationMaterials {
Parameters ExampleHeatSource::validParams() {
    Parameters p;
    return p.description("Historical two-dimensional validation material").formulaRevision("2")
        .requiredReal("formula","1","Legacy application model selector").range("formula",1,4)
        .input("temperature_celsius","temperature_celsius","C")
        .property("thermal_source","thermal_source","W/m2",false);
}
ExampleHeatSource::ExampleHeatSource(const Parameters& p):formula_(int(p.real("formula"))),temperature_(p.input("temperature_celsius")) {
    if(formula_!=p.real("formula"))throw std::runtime_error("Temporary material formula must be an integer");
}
MFEM_HOST_DEVICE double ExampleHeatSource::value(Point p) const {
    const double t=p[temperature_];
    if(formula_==1)return 1.e6;
    if(formula_==2)return 0.;
    return formula_==3?3.e6-1.e5*t:2.5e6-1.e4*t;
}
MFEM_HOST_DEVICE double ExampleHeatSource::direction(Point p,Point dp) const {
    const double t=p[temperature_],dt=dp[temperature_];
    return formula_<=2?0.:(formula_==3?-1.e5:-1.e4)*dt;
}
}
