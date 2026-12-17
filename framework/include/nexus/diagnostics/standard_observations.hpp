#pragma once
#include "mfem.hpp"
#include "nexus/diagnostics/observation.hpp"
#include <memory>
namespace Nexus {
class Field;
class RuntimeContext;
Observation scalarErrorObservation(Field &, std::shared_ptr<mfem::Coefficient>);
Observation scalarBoundsObservation(Field &, RuntimeContext &);
Observation scalarIntegralObservation(Field &, mfem::Coefficient *weight = nullptr,
                                      double reference = 0.);
// Discrete equation roles, not a physical-system name. The provider chooses the
// physical interpretation and normalization; the platform performs the actions.
Observation equationBalanceObservation(Field &, double absolute_reference);
Observation transportNumbersObservation(Field &, mfem::VectorCoefficient *, double diffusivity,
                                        double threshold, std::string policy, bool stabilized,
                                        RuntimeContext &);
} // namespace Nexus
