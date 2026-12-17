#pragma once
#include "mfem.hpp"
#include <cmath>
namespace Nexus::Neutronics {
MFEM_HOST_DEVICE inline double exponentialFeedback(double base,double slope,double reference,double temperature) {
    const double exponent=slope*(temperature-reference);
    return temperature>0. && exponent>=-700. && exponent<=700. ? base*exp(exponent) : NAN;
}
}
