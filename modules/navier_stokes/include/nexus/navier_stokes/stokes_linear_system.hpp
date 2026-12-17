#pragma once

#include "nexus/system/block_linear_system.hpp"

#include <map>
#include <string>

namespace Nexus {

class StokesLinearSystem final : public BlockLinearSystem {
public:
    StokesLinearSystem(SystemConfig config, FieldRegistry& fields, RuntimeContext& runtime,
                       ComponentRegistry& components);
    bool solve() override;
    std::unique_ptr<StateSnapshot> checkpointState()override;
    std::map<std::string, double> diagnostics() const override;

private:
    void validate() const;
    double block_residual_norm_ = -1.0;
    double divergence_residual_norm_ = -1.0;
    double velocity_amg_cg_iterations_ = -1.0;
    double velocity_amg_cg_residual_norm_ = -1.0;
    double pressure_mass_chebyshev_order_ = -1.0;
    double manufactured_velocity_norm_ = -1.0;
    double manufactured_pressure_norm_ = -1.0;
    double velocity_rhs_norm_ = -1.0;
    double pressure_rhs_norm_ = -1.0;
    double velocity_relative_error_ = -1.0;
    double pressure_quotient_relative_error_ = -1.0;
    double pressure_mass_weighted_mean_ = -1.0;
    bool pressure_policy_unchanged_ = true;
    bool velocity_auxiliary_assembled_ = false;
};

} // namespace Nexus
