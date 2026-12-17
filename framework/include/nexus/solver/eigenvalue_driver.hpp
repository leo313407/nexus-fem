#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/solver/stationary_driver.hpp"

namespace Nexus {

/** Standard platform workflow for generalized eigenvalue systems. */
class EigenvalueDriver {
public:
    EigenvalueDriver(RuntimeContext& runtime, SolveConfig::Eigenvalue config,
                     CouplingConfig coupling, std::vector<LinearSystem*> systems,
                     StationaryDriver::BeforeSystem before_system, const DependencySchedule* schedule = nullptr);
    bool run();
    int couplingIterations() const { return driver_.couplingIterations(); }
    double couplingRelativeError() const { return driver_.couplingRelativeError(); }
    double couplingDefect() const { return driver_.couplingDefect(); }
    const std::string& couplingScheme() const { return driver_.couplingScheme(); }

private:
    RuntimeContext& runtime_;
    SolveConfig::Eigenvalue config_;
    std::vector<LinearSystem*> systems_;
    StationaryDriver driver_;
};

} // namespace Nexus
