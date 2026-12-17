#include "ConductiveOutflow.hpp"
namespace SimplifiedPWR {
Nexus::Parameters ConductiveOutflow::validParams() {
    Nexus::Parameters p;return p.formulaRevision("1").affine().gradient("temperature_gradient","temperature","K").material("conductivity","pwr_conductivity","W/(m K)")
        .requiredReal("fraction","1","Conducting volume fraction").range("fraction",1e-12,1.);
}
ConductiveOutflow::ConductiveOutflow(const Nexus::Parameters& p):gradient_(p.gradient("temperature_gradient")),conductivity_(p.input("conductivity")),fraction_(p.real("fraction")) {}
MFEM_HOST_DEVICE Nexus::PointVector ConductiveOutflow::value(Nexus::Point p) const { return -fraction_*p[conductivity_]*p[gradient_]; }
MFEM_HOST_DEVICE Nexus::PointVector ConductiveOutflow::direction(Nexus::Point p,Nexus::Point dp) const { return -fraction_*(dp[conductivity_]*p[gradient_]+p[conductivity_]*dp[gradient_]); }
}
