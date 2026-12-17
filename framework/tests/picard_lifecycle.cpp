#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/time/time_driver.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

class FixedPointSystem final : public Nexus::TransientSystem {
public:
    FixedPointSystem(std::string name, Nexus::Field& field)
        : name_(std::move(name)), field_(field) {}

    const std::string& name() const override { return name_; }
    const std::string& actualAssembly() const override { return empty_; }
    const std::string& solverType() const override { return empty_; }
    const std::string& preconditionerType() const override { return empty_; }
    const Nexus::SolveStatistics& statistics() const override { return statistics_; }
    std::vector<Nexus::Field*> fields() const override { return {&field_}; }
    std::map<std::string, double> diagnostics() const override { return {}; }

    void setupTime(const Nexus::TimeState&) override { accepted_ = field_.solution()(0); }
    bool beginStep(const Nexus::TimeState&) override
    {
        accepted_ = field_.solution()(0);
        return true;
    }
    bool advanceStep(Nexus::TimeState&) override
    {
        const double candidate = 1.0 + 0.5 * input_;
        field_.solution() = candidate;
        statistics_.calls++;
        statistics_.converged = true;
        statistics_.final_norm = std::abs(candidate - input_);
        return true;
    }
    void acceptStep(const Nexus::TimeState&) override { accepted_ = field_.solution()(0); }
    void rejectStep(const Nexus::TimeState&) override
    {
        field_.solution() = accepted_;
        reject_calls_++;
    }
    void saveState(const std::filesystem::path& directory) const override
    {
        std::ofstream output(directory / "state.txt");
        output.precision(17);
        output << accepted_ << '\n';
        if (!output) { throw std::runtime_error("Cannot write Picard-lifecycle qualification checkpoint payload"); }
    }
    void loadState(const std::filesystem::path& directory, const Nexus::TimeState&) override
    {
        std::ifstream input(directory / "state.txt");
        input >> accepted_;
        if (!input) { throw std::runtime_error("Cannot read Picard-lifecycle qualification checkpoint payload"); }
        field_.solution() = accepted_;
    }

    void captureInput() { input_ = field_.solution()(0); }
    int rejectCalls() const { return reject_calls_; }

private:
    std::string name_;
    Nexus::Field& field_;
    std::string empty_;
    Nexus::SolveStatistics statistics_;
    double accepted_ = 0.0;
    double input_ = 0.0;
    int reject_calls_ = 0;
};

struct RunResult {
    bool success = false;
    double value = 0.0;
    Nexus::TimeState state;
    int iterations = 0;
    int rejects = 0;
    std::string failure_location;
    std::vector<Nexus::TimeDriver::IterationMetrics> metrics;
};

RunResult runCase(Nexus::RuntimeContext& runtime, const std::filesystem::path& checkpoint,
                  const std::string& method, double final_time, int checkpoint_interval,
                  const std::filesystem::path& restart_from = {}, bool inject_fault = false,
                  const std::string& scheme = "picard")
{
    mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(1, 1, mfem::Element::QUADRILATERAL);
    Nexus::FieldConfig descriptor;
    descriptor.name = "state";
    descriptor.mesh = "mesh";
    descriptor.family = "H1";
    descriptor.order = 1;
    descriptor.components = 1;
    Nexus::Field field(descriptor, mesh);
    field.solution() = 0.0;
    FixedPointSystem system("fixed_point", field);

    Nexus::TimeConfig time;
    time.enabled = true;
    time.initial = 0.0;
    time.final = final_time;
    time.dt = 1.0;
    time.max_steps = 4;
    time.checkpoint_interval = checkpoint_interval;
    time.checkpoint_directory = checkpoint.string();
    time.restart_from = restart_from.string();

    Nexus::CouplingConfig coupling;
    coupling.scheme = scheme;
    coupling.max_iterations = 80;
    coupling.relative_tolerance = 1.0e-8;
    coupling.relaxation = 0.5;
    coupling.relaxation_method = method;
    if (inject_fault) {
        coupling.fault_injection.enabled = true;
        coupling.fault_injection.rank = runtime.size() - 1;
        coupling.fault_injection.subsystem = system.name();
        coupling.fault_injection.iteration = 2;
    }

    Nexus::TimeDriver driver(runtime, time, coupling, {&system},
        [&](const std::string&, const std::string& frequency) {
            if (frequency == "per_iteration") { system.captureInput(); }
        }, "picard-fixed-point-v1");
    RunResult result;
    result.success = driver.run();
    result.value = field.solution()(0);
    result.state = driver.state();
    result.iterations = driver.couplingIterations();
    result.rejects = system.rejectCalls();
    result.failure_location = driver.failureLocation();
    result.metrics = driver.iterationMetrics();
    return result;
}

void require(bool condition, const std::string& message)
{
    if (!condition) { throw std::runtime_error(message); }
}

void validateMetrics(const std::vector<Nexus::TimeDriver::IterationMetrics>& metrics)
{
    require(metrics.size() >= 2, "Picard-lifecycle qualification iteration metrics are incomplete");
    bool adapted = false;
    for (const auto& metric : metrics) {
        require(std::isfinite(metric.update_min) && std::isfinite(metric.update_max) &&
                std::isfinite(metric.update_mean) && std::isfinite(metric.residual_min) &&
                std::isfinite(metric.residual_max) && std::isfinite(metric.residual_mean),
                "Picard-lifecycle qualification iteration metrics contain a non-finite value");
        require(metric.update_min <= metric.update_mean &&
                metric.update_mean <= metric.update_max,
                "Picard-lifecycle qualification global update min/mean/max ordering is invalid");
        require(metric.residual_min <= metric.residual_mean &&
                metric.residual_mean <= metric.residual_max,
                "Picard-lifecycle qualification global residual min/mean/max ordering is invalid");
        adapted = adapted || std::abs(metric.relaxation - 0.5) > 1.0e-12;
    }
    require(adapted, "Aitken relaxation never changed from its initial value");
}

} // namespace

int main(int argc, char** argv)
{
    if (argc != 2) {
        std::cerr << "usage: picard_lifecycle_picard_lifecycle <output-directory>\n";
        return 2;
    }
    try {
        Nexus::RuntimeContext runtime(argc, argv, "cpu");
        const std::filesystem::path output = argv[1];
        if (runtime.isRoot()) { std::filesystem::remove_all(output); }
        runtime.barrier();

        const auto fixed = runCase(runtime, output / "fixed", "fixed", 1.0, 0);
        const auto aitken = runCase(runtime, output / "aitken", "aitken", 1.0, 0);
        const auto staggered = runCase(runtime, output / "staggered", "fixed", 1.0, 0,
                                       {}, false, "staggered_once");
        require(fixed.success && aitken.success, "Fixed/Aitken reference run failed");
        require(std::abs(fixed.value - aitken.value) < 5.0e-8,
                "Fixed and Aitken converged states differ");
        require(aitken.iterations < fixed.iterations,
                "Aitken did not improve on fixed relaxation iteration count");
        validateMetrics(aitken.metrics);
        const auto anderson = runCase(runtime, output / "anderson", "anderson", 1.0, 0);
        require(anderson.success && std::abs(anderson.value - 2.0) < 1.0e-12 &&
                anderson.iterations < fixed.iterations &&
                anderson.metrics.back().fixed_point_defect < 1.0e-8,
                "Anderson did not reach the independent fixed point with a small defect");
        require(staggered.success && staggered.iterations == 0 &&
                std::abs(staggered.value - 1.0) < 1.0e-15 && staggered.metrics.empty(),
                "staggered_once compatibility failed");

        const auto fault = runCase(runtime, output / "fault", "aitken", 1.0, 0, {}, true);
        require(!fault.success, "Injected Picard-lifecycle qualification fault was not rejected");
        require(fault.state.time == 0.0 && fault.state.accepted_steps == 0 &&
                fault.state.attempted_steps == 1,
                "Injected Picard-lifecycle qualification fault changed accepted time state");
        require(std::abs(fault.value) < 1.0e-15 && fault.rejects > 0,
                "Injected Picard-lifecycle qualification fault did not roll back the subsystem field");
        const std::string expected_location = "rank=" + std::to_string(runtime.size() - 1) +
            ",subsystem=fixed_point,iteration=2";
        require(fault.failure_location == expected_location,
                "Injected Picard-lifecycle qualification fault location was not reported collectively");

        const auto continuous = runCase(runtime, output / "continuous", "aitken", 2.0, 0);
        const auto seed = runCase(runtime, output / "seed", "aitken", 1.0, 1);
        const auto restarted = runCase(runtime, output / "restarted", "aitken", 2.0, 0,
                                       output / "seed");
        require(continuous.success && seed.success && restarted.success,
                "Picard-lifecycle qualification continuous/restart run failed");
        require(continuous.state.time == restarted.state.time &&
                continuous.state.accepted_steps == restarted.state.accepted_steps &&
                std::abs(continuous.value - restarted.value) < 1.0e-13,
                "Picard-lifecycle qualification Picard continuous/restart identity failed");

        if (runtime.isRoot()) {
            std::filesystem::create_directories(output);
            std::ofstream evidence(output / "summary.txt");
            evidence.precision(17);
            evidence << "mpi_size " << runtime.size() << '\n'
                     << "fixed_iterations " << fixed.iterations << '\n'
                     << "aitken_iterations " << aitken.iterations << '\n'
                     << "anderson_iterations " << anderson.iterations << '\n'
                     << "anderson_fixed_point_defect " << anderson.metrics.back().fixed_point_defect << '\n'
                     << "fixed_value " << fixed.value << '\n'
                     << "aitken_value " << aitken.value << '\n'
                     << "staggered_value " << staggered.value << '\n'
                     << "fault_location " << fault.failure_location << '\n'
                     << "rollback_value " << fault.value << '\n'
                     << "continuous_value " << continuous.value << '\n'
                     << "restart_value " << restarted.value << '\n'
                     << "iteration_metrics " << aitken.metrics.size() << '\n';
            for (const auto& metric : aitken.metrics) {
                evidence << "metric " << metric.step << ' ' << metric.iteration << ' '
                         << metric.relaxation << ' ' << metric.update_min << ' '
                         << metric.update_max << ' ' << metric.update_mean << ' '
                         << metric.residual_min << ' ' << metric.residual_max << ' '
                         << metric.residual_mean << '\n';
            }
            std::cout << "Picard-lifecycle qualification Aitken/reference, fault rollback, restart identity, and global "
                         "iteration metrics passed on " << runtime.size() << " ranks\n";
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Picard-lifecycle qualification Picard lifecycle failure: " << error.what() << '\n';
        return 1;
    }
}
