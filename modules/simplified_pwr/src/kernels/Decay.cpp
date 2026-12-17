#include "Decay.hpp"
#include <cmath>
#include <stdexcept>

namespace SimplifiedPWR {
Nexus::Parameters Decay::validParams() {
    Nexus::Parameters p;
    return p.formulaRevision("1").affine().description("Local precursor decay/emission lambda C")
        .input("concentration","precursor_density","1/m3")
        .requiredReal("lambda","1/s","Positive decay constant").range("lambda",1e-30,1e30);
}
Decay::Decay(const Nexus::Parameters& p) : concentration_(p.input("concentration")),lambda_(p.real("lambda")) {}
MFEM_HOST_DEVICE double Decay::value(Nexus::Point p) const {
    return lambda_*p[concentration_];
}
MFEM_HOST_DEVICE double Decay::direction(Nexus::Point p,Nexus::Point dp) const {
    return lambda_*dp[concentration_];
}
}
