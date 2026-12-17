#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/coefficient/coefficient_registry.hpp"
#include "nexus/system/linear_system.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/solver/eigenvalue_driver.hpp"
#include "nexus/solver/steady_driver.hpp"
#include "nexus/time/time_driver.hpp"
#include "nexus/visualization/paraview_writer.hpp"
#include "nexus/material/material.hpp"

#include <map>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace Nexus {

class Application {
public:
    using ModuleRegistrar = std::function<void(ComponentRegistry&)>;
    Application(CaseConfig config, RuntimeContext& runtime, std::string case_path,
                ModuleRegistrar registrar);
    int run();
    void inspect();
    void setOutputDirectory(std::string directory) { config_.output.directory = std::move(directory); }
    void setMetricsPath(std::string path) { config_.output.metrics = std::move(path); }

private:
    void setup();
    void setupCoupling();
    void collectDependencies();
    void refreshInputs(const std::string&, const std::string&);
    bool solve();
    bool solveSteady();
    bool solveEigenvalue();
    bool solveTransient();
    bool solveInitialSteady(std::vector<LinearSystem*>& participants);
    void writeOutputs(int exit_code, double total_seconds);
    const SystemConfig& systemConfig(const std::string& name) const;

    CaseConfig config_;
    RuntimeContext& runtime_;
    std::string case_path_;
    MeshRegistry meshes_;
    FieldRegistry fields_;
    ComponentRegistry components_;
    CouplingGraph coupling_;
    std::vector<DependencyDescriptor> dependencies_;
    DependencySchedule declaration_graph_;
    DependencySchedule schedule_;
    CoefficientRegistry coefficients_;
    MaterialRuntime material_runtime_;
    std::vector<std::unique_ptr<LinearSystem>> systems_;
    std::map<std::string, std::string> system_fields_;
    int picard_iterations_ = 0;
    double picard_error_ = 0.0;
    double picard_defect_ = 0.0;
    std::vector<TimeDriver::IterationMetrics> picard_iteration_metrics_;
    std::string picard_failure_location_;
    std::string coupling_scheme_ = "none";
    std::string solve_mode_ = "steady";
    double setup_seconds_ = 0.0;
    double initial_steady_seconds_ = 0.0;
    double solve_seconds_ = 0.0;
    bool initial_steady_executed_ = false;
    bool initial_steady_converged_ = false;
    int initial_steady_iterations_ = 0;
    TimeState time_state_;
    std::map<std::string,double> pseudo_metrics_;
    std::unique_ptr<ParaViewWriter> paraview_writer_;
};

} // namespace Nexus
