#include "nexus/field/field_registry.hpp"
#include "nexus/time/time_driver.hpp"
#include <array>
#include <optional>
#include <iostream>
#include <functional>

namespace {
class SmallUpdates final : public Nexus::TransientSystem {
public:
    SmallUpdates(Nexus::Field& large, Nexus::Field& small) : large_(large), small_(small) {}
    const std::string& name() const override { return name_; }
    const std::string& actualAssembly() const override { return name_; }
    const std::string& solverType() const override { return name_; }
    const std::string& preconditionerType() const override { return name_; }
    const Nexus::SolveStatistics& statistics() const override { return stats_; }
    std::vector<Nexus::Field*> fields() const override { return {&large_, &small_}; }
    std::map<std::string,double> diagnostics() const override { return {}; }
    std::optional<Nexus::SteadyAssessment> assessSteadyState() override { return Nexus::SteadyAssessment{0.,0.}; }
    void setupTime(const Nexus::TimeState&) override {}
    bool beginStep(const Nexus::TimeState&) override { return true; }
    bool advanceStep(Nexus::TimeState&) override {
        large_.solution() += 1.e8;
        small_.solution() += 1.e-9;
        stats_.converged = true;
        return true;
    }
    void acceptStep(const Nexus::TimeState&) override {}
    void rejectStep(const Nexus::TimeState&) override {}
    void saveState(const std::filesystem::path&) const override {}
    void loadState(const std::filesystem::path&, const Nexus::TimeState&) override {}
private:
    Nexus::Field& large_;
    Nexus::Field& small_;
    Nexus::SolveStatistics stats_;
    const std::string name_ = "small_updates";
};
}

int main(int argc, char** argv)
{
    Nexus::RuntimeContext runtime(argc, argv, argc > 1 ? argv[1] : "cpu", "round_robin_shared");
    if (runtime.size() != 2) return 2;
    Nexus::MeshRegistry meshes;
    Nexus::MeshConfig mesh;
    mesh.name = "mesh"; mesh.nx = 4; mesh.ny = 4; mesh.parallel = true;
    meshes.create(mesh, runtime.communicator());
    // Deterministically invert the *address* order on rank 1 while keeping the
    // logical construction, participant and field-name order identical.
    std::array<std::optional<Nexus::Field>,2> slots;
    Nexus::FieldConfig config;
    config.mesh = "mesh"; config.family = "H1"; config.order = 1; config.unit = "1";
    config.name = "large"; config.initial_value = 1.e17;
    auto& large = slots[runtime.rank()].emplace(config, meshes.get("mesh"));
    config.name = "small"; config.initial_value = 1.;
    auto& small = slots[1-runtime.rank()].emplace(config, meshes.get("mesh"));
    if (runtime.sum(std::less<Nexus::Field*>{}(&large,&small) ? 1. : 0.) != 1.) return 3;
    SmallUpdates system(large, small);
    Nexus::TimeConfig time;
    time.dt = 1.; time.final = 100.; time.max_steps = 2;
    time.pseudo.enabled = true;
    Nexus::CouplingConfig coupling;
    coupling.scheme = "staggered_once";
    coupling.field_scales = {{"large",1.e17},{"small",1.}};
    Nexus::TimeDriver driver(runtime,time,coupling,{&system},{},"stable-pseudo-update-order");
    const bool passed = driver.run();
    const double update = driver.steadyMetrics().at("pseudo.steady_update");
    if (runtime.isRoot()) std::cout << "scaled_update=" << update << " accepted=" << driver.state().accepted_steps << '\n';
    return passed && driver.state().accepted_steps == 1 && std::abs(update-1.e-9) < 1.e-15 ? 0 : 1;
}
