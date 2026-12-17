#include "nexus/neutronics/FissionHeat.hpp"
namespace Nexus::Neutronics {
Parameters FissionHeat::validParams() {
    Parameters p;
    p.description("Fission heat E Sigma_f0 [1-alpha(T-T0)] phi")
     .requiredReal("ef","J","Energy per fission")
     .requiredReal("sigma0","1/m","Reference macroscopic fission cross section")
     .requiredReal("alpha","1/K","Temperature slope")
     .requiredReal("reference","K","Reference temperature")
     .input("temperature","temperature","K").input("flux","neutron_flux","1/(m2 s)")
     .property("heat_source","volumetric_heat_source","W/m3");
    return p;
}
FissionHeat::FissionHeat(const Parameters& p)
 :temperature_(p.input("temperature")),flux_(p.input("flux")),energy_(p.real("ef")),
  cross_section_(p.real("sigma0")),slope_(p.real("alpha")),reference_(p.real("reference")) {}
MFEM_HOST_DEVICE double FissionHeat::value(Point x)const {
    return energy_*cross_section_*(1-slope_*(x[temperature_]-reference_))*x[flux_];
}
MFEM_HOST_DEVICE double FissionHeat::direction(Point x,Point dx)const {
    return energy_*cross_section_*((1-slope_*(x[temperature_]-reference_))*dx[flux_]
        -slope_*x[flux_]*dx[temperature_]);
}
}
