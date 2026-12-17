#pragma once
#include "nexus/Function.hpp"
#include "nexus/Kernel.hpp"
namespace Nexus {
// Prescribed scalar data only: value(x,t), no unknown-dependent face response.
struct DirichletValue : ScalarFunction {};
struct NeumannFlux : ScalarFunction {};
struct RobinCoefficient : ScalarFunction {};
// Unknown-dependent exterior flux: integral v (q dot n). Values and physical
// gradients are interior traces; the platform supplies the outward normal.
struct BoundaryFluxKernel : FluxKernel {};
// Scalar exterior response: integral v f.
struct BoundaryValueKernel : ValueKernel {};
}
