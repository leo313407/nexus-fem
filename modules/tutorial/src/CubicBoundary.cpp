#include "CubicBoundary.hpp"
Nexus::Parameters CubicBoundary::validParams() {
    Nexus::Parameters p;p.description("Outward nonlinear boundary response u^3-1");
    p.input("concentration","concentration","1");return p;
}
CubicBoundary::CubicBoundary(const Nexus::Parameters& p):u_(p.input("concentration")){}
MFEM_HOST_DEVICE double CubicBoundary::value(Nexus::Point p)const {return p[u_]*p[u_]*p[u_]-1.;}
MFEM_HOST_DEVICE double CubicBoundary::direction(Nexus::Point p,Nexus::Point d)const {return 3.*p[u_]*p[u_]*d[u_];}
