#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/time/time_driver.hpp"

#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <stdexcept>

namespace {

class TestSystem final : public Nexus::TransientSystem {
public:
    explicit TestSystem(Nexus::Field& field) : field_(field) {}
    const std::string& name() const override { return name_; }
    const std::string& actualAssembly() const override { return empty_; }
    const std::string& solverType() const override { return empty_; }
    const std::string& preconditionerType() const override { return empty_; }
    const Nexus::SolveStatistics& statistics() const override { return statistics_; }
    std::vector<Nexus::Field*> fields() const override { return {&field_}; }
    std::map<std::string, double> diagnostics() const override { return {}; }
    void setupTime(const Nexus::TimeState&) override {}
    bool beginStep(const Nexus::TimeState&) override { return true; }
    bool advanceStep(Nexus::TimeState&) override { return true; }
    void acceptStep(const Nexus::TimeState&) override {}
    void rejectStep(const Nexus::TimeState&) override {}
    void saveState(const std::filesystem::path& directory) const override
    {
        std::ofstream output(directory / "state.txt");
        output << "ok\n";
    }
    void loadState(const std::filesystem::path& directory, const Nexus::TimeState&) override
    {
        std::ifstream input(directory / "state.txt");
        std::string value;
        input >> value;
        if (value != "ok") { throw std::runtime_error("Invalid test checkpoint payload"); }
    }

private:
    Nexus::Field& field_;
    std::string name_ = "test";
    std::string empty_;
    Nexus::SolveStatistics statistics_;
};

bool throws(const std::function<void()>& operation)
{
    try { operation(); }
    catch (const std::exception&) { return true; }
    return false;
}

} // namespace

int main(int argc, char** argv)
{
    if (argc != 2) {
        std::cerr << "usage: state_integrity_state_integrity <checkpoint-directory>\n";
        return 2;
    }
    try {
        Nexus::RuntimeContext runtime(argc, argv, "cpu");
        const std::filesystem::path checkpoint = argv[1];
        if (runtime.isRoot()) { std::filesystem::remove_all(checkpoint); }
        runtime.barrier();

        mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
        Nexus::FieldConfig descriptor;
        descriptor.name = "state";
        descriptor.mesh = "mesh";
        descriptor.family = "H1";
        descriptor.order = 1;
        descriptor.components = 1;
        Nexus::Field field(descriptor, mesh);
        TestSystem system(field);
        Nexus::TimeConfig time;
        time.checkpoint_directory = checkpoint.string();
        time.restart_from = checkpoint.string();
        Nexus::CouplingConfig coupling;
        Nexus::TimeDriver driver(runtime, time, coupling, {&system}, {}, "state-integrity-fixed-fingerprint");
        driver.writeCheckpoint();
        driver.restoreCheckpoint();

        mesh.GetVertex(0)[0] += runtime.rank() == 0 ? 0.125 : 0.0;
        const bool wrong_mesh_rejected = throws([&] { driver.restoreCheckpoint(); });
        if (!runtime.allTrue(wrong_mesh_rejected)) {
            throw std::runtime_error("Same-size different mesh was not rejected collectively");
        }
        mesh.GetVertex(0)[0] -= runtime.rank() == 0 ? 0.125 : 0.0;

        if (runtime.isRoot()) {
            std::ofstream corrupt(checkpoint / "step-00000000" / "systems" / "test" /
                                  "rank-00000000" / "partition.txt", std::ios::app);
            corrupt << "damaged metadata\n";
        }
        runtime.barrier();
        const bool corrupt_metadata_rejected = throws([&] { driver.restoreCheckpoint(); });
        if (!runtime.allTrue(corrupt_metadata_rejected)) {
            throw std::runtime_error("Damaged metadata was not rejected collectively");
        }

        mfem::Mesh owner_mesh = mfem::Mesh::MakeCartesian2D(1, 1, mfem::Element::QUADRILATERAL);
        Nexus::Field external(descriptor, owner_mesh);
        mfem::H1_FECollection collection(1, 2);
        mfem::FiniteElementSpace first_space(&owner_mesh, &collection);
        mfem::FiniteElementSpace second_space(&owner_mesh, &collection);
        mfem::GridFunction first(&first_space);
        mfem::GridFunction second(&second_space);
        auto owner = std::make_shared<int>(1);
        external.bindExternal(first, owner);
        auto stale = external.view();
        external.bindExternal(second, owner);
        if (!throws([&] { (void)stale.solution(); })) {
            throw std::runtime_error("Rebind did not invalidate the prior field view generation");
        }
        auto expired = external.view();
        owner.reset();
        if (!throws([&] { (void)expired.solution(); })) {
            throw std::runtime_error("Owner destruction did not invalidate the field view");
        }

        if (runtime.isRoot()) {
            std::cout << "state-integrity qualification correct restart, mesh hash rejection, metadata rejection, "
                         "and field owner/generation checks passed\n";
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "state-integrity qualification state integrity failure: " << error.what() << '\n';
        return 1;
    }
}
