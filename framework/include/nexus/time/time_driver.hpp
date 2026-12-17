#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/solver/dependency_schedule.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/time/transient_system.hpp"

#include <filesystem>
#include <functional>
#include <string>
#include <vector>

namespace Nexus {

class TimeDriver {
public:
    struct IterationMetrics {
        int step = 0;
        int iteration = 0;
        double relaxation = 1.0;
        double fixed_point_defect = 0.0;
        double update_min = 0.0;
        double update_max = 0.0;
        double update_mean = 0.0;
        double residual_min = 0.0;
        double residual_max = 0.0;
        double residual_mean = 0.0;
        std::size_t block = 0;
        bool has_residual_monitor = false;
        double residual_l2 = 0.0, initial_residual_l2 = 0.0, normalized_residual_l2 = 0.0;
    };
    using BeforeSystem = std::function<void(const std::string&, const std::string&)>;
    using StepObserver = std::function<void(const TimeState&)>;

    TimeDriver(RuntimeContext& runtime, TimeConfig config, CouplingConfig coupling,
               std::vector<LinearSystem*> systems,
               BeforeSystem before_system, std::string case_fingerprint,
               StepObserver observer = {}, const DependencySchedule* schedule = nullptr, std::function<std::unique_ptr<StateSnapshot>()> checkpoint_inputs = {}, std::function<void()> publish_accepted = {});
    bool run();
    const TimeState& state() const { return state_; }
    int couplingIterations() const { return coupling_iterations_; }
    double couplingRelativeError() const { return coupling_relative_error_; }
    double couplingDefect() const { return coupling_defect_; }
    const std::vector<IterationMetrics>& iterationMetrics() const { return iteration_metrics_; }
    const std::string& failureLocation() const { return failure_location_; }
    const std::map<std::string,double>& steadyMetrics() const { return steady_metrics_; }
    void writeCheckpoint() const;
    void restoreCheckpoint();

private:
    std::filesystem::path checkpointPath() const;
    bool initialized_ = false,recovery_failed_ = false;
    std::function<void()> publish_accepted_;
    std::function<std::unique_ptr<StateSnapshot>()> checkpoint_inputs_;
    const DependencySchedule* schedule_;
    RuntimeContext& runtime_;
    TimeConfig config_;
    CouplingConfig coupling_;
    std::vector<LinearSystem*> systems_;
    BeforeSystem before_system_;
    std::string case_fingerprint_;
    StepObserver observer_;
    TimeState state_;
    int coupling_iterations_ = 0;
    double coupling_relative_error_ = 0.0;
    double coupling_defect_ = 0.0;
    std::vector<IterationMetrics> iteration_metrics_;
    std::string failure_location_;
    std::map<std::string,double> steady_metrics_;
};

} // namespace Nexus
