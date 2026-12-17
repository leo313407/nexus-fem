#pragma once

#include "nexus/boundary/directional_boundary_condition.hpp"
#include "nexus/config/case_config.hpp"

namespace mfem::navier {
class NavierSolver;
}

namespace Nexus {

class FreeSlipBoundaryCondition final : public NormalValueBoundaryCondition,
                                        public TangentialFluxBoundaryCondition {
public:
    explicit FreeSlipBoundaryCondition(const BoundaryConfig& config);

    void apply(mfem::navier::NavierSolver& solver, mfem::Mesh& mesh) const;
};

} // namespace Nexus
