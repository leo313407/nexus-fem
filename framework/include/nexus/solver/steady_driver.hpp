#pragma once

#include "nexus/solver/stationary_driver.hpp"

namespace Nexus {

/** Standard platform workflow for steady fixed-source systems. */
class SteadyDriver {
public:
    SteadyDriver(RuntimeContext& runtime, CouplingConfig coupling,
                 std::vector<LinearSystem*> systems,
                 StationaryDriver::BeforeSystem before_system, const DependencySchedule* schedule = nullptr);
    bool run();
    int couplingIterations() const { return driver_.couplingIterations(); }
    double couplingRelativeError() const { return driver_.couplingRelativeError(); }
    double couplingDefect() const { return driver_.couplingDefect(); }
    const std::string& couplingScheme() const { return driver_.couplingScheme(); }

private:
    StationaryDriver driver_;
};

} // namespace Nexus
