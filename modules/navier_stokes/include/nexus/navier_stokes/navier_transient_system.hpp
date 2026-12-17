#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/time/transient_system.hpp"

#include <memory>

namespace mfem::navier {
class NavierSolver;
}

namespace Nexus {

class NavierTransientSystem final : public TransientSystem {
public:
    NavierTransientSystem(SystemConfig config, FieldRegistry& fields,
                          RuntimeContext& runtime, CouplingGraph& coupling);
    ~NavierTransientSystem() override;

    const std::string& name() const override { return config_.name; }
    const std::string& actualAssembly() const override { return assembly_; }
    const std::string& solverType() const override { return solver_type_; }
    const std::string& preconditionerType() const override { return preconditioner_; }
    const SolveStatistics& statistics() const override { return statistics_; }
    std::vector<Field*> fields() const override { return {&velocity_, &pressure_}; }
    std::map<std::string, double> diagnostics() const override;

    std::unique_ptr<StateSnapshot> checkpointState()override;
    void setupTime(const TimeState& state) override;
    bool beginStep(const TimeState& state) override;
    bool advanceStep(TimeState& state) override;
    void acceptStep(const TimeState& state) override;
    void rejectStep(const TimeState& state) override;
    void saveState(const std::filesystem::path& directory) const override;
    void loadState(const std::filesystem::path& directory, const TimeState& state) override;

private:
    void validate() const;
    void updateStepDiagnostics(double dt);
    void updateAcceptedErrors(double time);
    void updateAcceptedFlowDiagnostics();

    SystemConfig config_;
    RuntimeContext& runtime_;
    CouplingGraph& coupling_;
    Field& velocity_;
    Field& pressure_;
    std::string exact_solution_;
    double viscosity_ = 1.0;
    bool partial_assembly_ = true;
    bool numerical_integration_ = false;
    int bdf_order_ = 1;
    double max_cfl_ = 1.0e30;
    std::string heat_source_system_;
    mfem::GridFunction* buoyancy_temperature_ = nullptr;
    double coupling_strength_ = 1.0;
    double buoyancy_reference_temperature_ = 0.0;
    std::shared_ptr<void> field_owner_token_ = std::make_shared<int>(0);
    mfem::Vector accepted_pressure_;
    std::unique_ptr<mfem::navier::NavierSolver> solver_;
    SolveStatistics statistics_;
    std::string assembly_;
    std::string solver_type_ = "navier_split";
    std::string preconditioner_;
    bool setup_ = false;
    bool hypre_policy_restored_ = true;
    double velocity_l2_error_ = -1.0;
    double pressure_l2_error_ = -1.0;
    double divergence_l2_ = -1.0;
    double net_boundary_mass_flux_ = 0.0;
    double kinetic_energy_ = -1.0;
    double cfl_ = 0.0;
    int velocity_mass_solver_iterations_ = 0;
    int pressure_iterations_ = 0;
    int helmholtz_iterations_ = 0;
    double mass_residual_ = 0.0;
    double pressure_residual_ = 0.0;
    double helmholtz_residual_ = 0.0;
    double buoyancy_temperature_min_ = 0.0;
    double buoyancy_temperature_max_ = 0.0;
};

} // namespace Nexus
