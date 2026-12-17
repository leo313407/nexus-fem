#pragma once
#include "mfem.hpp"

namespace Nexus {
// YAML -2 selects the declared-field rule; -1 retains per-element FE defaults.
int l2IntegrationOrder(double requested, int field_order);
double relativeL2Error(double error, double reference_norm);
// Same per-element quadrature and absolute element-integral convention as
// GridFunction::ComputeL2Error, with one global sum on parallel spaces.
double referenceL2Norm(const mfem::FiniteElementSpace &, mfem::Coefficient &, int order);
double referenceL2Norm(const mfem::FiniteElementSpace &, mfem::VectorCoefficient &, int order);
double vectorL2Error(const mfem::GridFunction &, mfem::VectorCoefficient &,
                     int order = -1, bool relative = false);
} // namespace Nexus
