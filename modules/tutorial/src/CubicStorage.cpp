#include "CubicStorage.hpp"
Nexus::Parameters CubicStorage::validParams() {
    Nexus::Parameters p;p.description("Mathematical stored quantity U(u)=u+u^3");
    p.input("concentration","concentration","1");return p;
}
CubicStorage::CubicStorage(const Nexus::Parameters& p):u_(p.input("concentration")){}
MFEM_HOST_DEVICE double CubicStorage::value(Nexus::Point p)const {const double u=p[u_];return u+u*u*u;}
MFEM_HOST_DEVICE double CubicStorage::direction(Nexus::Point p,Nexus::Point d)const {return (1.+3.*p[u_]*p[u_])*d[u_];}
