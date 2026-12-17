#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/solver/dependency_schedule.hpp"

#include <functional>
#include <string>
#include <vector>

namespace Nexus {

class Field;
class LinearSystem;
class RuntimeContext;

/** Common coupling lifecycle shared by steady and eigenvalue workflows. */
class StationaryDriver {
public:
    using BeforeSystem = std::function<void(const std::string&, const std::string&)>;
    using SystemSolve = std::function<bool(LinearSystem&)>;

    StationaryDriver(RuntimeContext& runtime, CouplingConfig coupling,
                     std::vector<LinearSystem*> systems,
                     BeforeSystem before_system, SystemSolve solve_system,
                     std::string workflow_name, const DependencySchedule* schedule = nullptr);
    bool run();
    int couplingIterations() const { return coupling_iterations_; }
    double couplingRelativeError() const { return coupling_relative_error_; }
    double couplingDefect() const { return coupling_defect_; }
    const std::string& couplingScheme() const { return coupling_scheme_; }

private:
    const DependencySchedule* schedule_;
    RuntimeContext& runtime_;
    CouplingConfig coupling_;
    std::vector<LinearSystem*> systems_;
    BeforeSystem before_system_;
    SystemSolve solve_system_;
    std::string workflow_name_;
    std::string coupling_scheme_ = "staggered_once";
    int coupling_iterations_ = 0;
    double coupling_relative_error_ = 0.0;
    double coupling_defect_ = 0.0;
};

} // namespace Nexus
