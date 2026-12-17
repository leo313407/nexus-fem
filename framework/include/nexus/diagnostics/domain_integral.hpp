#pragma once

#include "mfem.hpp"
#include <vector>

namespace Nexus {

double domainIntegral(const mfem::GridFunction& field);
// Integral weight*(field-reference), using the scalar mass quadrature rule.
double weightedDomainIntegral(const mfem::GridFunction&, mfem::Coefficient& weight, double reference = 0.0);
// Pair a scalar true-DOF weak vector with the FE representation of one.
double constantTestPairing(const mfem::FiniteElementSpace&, const mfem::Vector& weak_vector);
std::vector<double> constantTestPairings(const mfem::FiniteElementSpace&, const std::vector<const mfem::Vector*>&);
double domainVolume(const mfem::FiniteElementSpace& space);
void requireCompatibleDistribution(const mfem::FiniteElementSpace& source,
                                   const mfem::FiniteElementSpace& target);

} // namespace Nexus
