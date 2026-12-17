#include "nexus/solver/local_ilu.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/runtime/performance.hpp"
#include "nexus/config/case_fingerprint.hpp"
#include <cmath>
#include <iostream>
#include <vector>

int main(int argc, char** argv)
{
    Nexus::RuntimeContext runtime(argc, argv, argc > 1 ? argv[1] : "cpu", "round_robin_shared");
    auto mesh = mfem::Mesh::MakeCartesian2D(10, 9, mfem::Element::QUADRILATERAL, true, 1.3, .7);
    mfem::ParMesh parallel(runtime.communicator(), mesh);
    mfem::H1_FECollection collection(1, 2);
    mfem::ParFiniteElementSpace space(&parallel, &collection);
    mfem::ConstantCoefficient mass(2.0), diffusion(.3);
    mfem::Vector direction(2); direction[0] = .7; direction[1] = -.2;
    mfem::VectorConstantCoefficient velocity(direction);
    mfem::ParBilinearForm form(&space);
    form.AddDomainIntegrator(new mfem::MassIntegrator(mass));
    form.AddDomainIntegrator(new mfem::DiffusionIntegrator(diffusion));
    form.AddDomainIntegrator(new mfem::ConvectionIntegrator(velocity));
    form.Assemble(); form.Finalize();
    std::unique_ptr<mfem::HypreParMatrix> matrix(form.ParallelAssemble());
    mfem::Vector exact(space.GetTrueVSize()), rhs(exact.Size()), reference(exact.Size());
    exact.Randomize(93 + runtime.rank()); exact.UseDevice(true);
    matrix->Mult(exact, rhs);
    mfem::HypreILU legacy;
    legacy.SetLevelOfFill(1); legacy.SetType(0); legacy.SetMaxIter(1);
    legacy.SetTol(0.); legacy.SetPrintLevel(0); legacy.SetOperator(*matrix);
    legacy.Mult(rhs, reference);
    auto norm = [&](const mfem::Vector& v) { return std::sqrt(runtime.sum(v * v)); };
    std::vector<mfem::Vector> applications;
    Nexus::CaseConfig identity;
    identity.systems.emplace_back();
    identity.systems[0].solver.preconditioner = "local_ilu";
    const auto original_identity = Nexus::physicsFingerprint(identity);
    auto grouped = identity;
    grouped.solve.groups.resize(2);
    grouped.solve.groups[0].name = "first";
    grouped.solve.groups[1].name = "second";
    auto changed = identity.systems[0].solver;
    changed.local_ilu.fill_level = 0;
    grouped.solve.groups[0].solver = changed;
    const auto first_group_identity = Nexus::physicsFingerprint(grouped);
    grouped.solve.groups[0].solver.reset();
    grouped.solve.groups[1].solver = changed;
    if (Nexus::physicsFingerprint(grouped) == first_group_identity) return 6;
    for (int option = 0; option < 5; ++option) {
        Nexus::LocalILUConfig config;
        if (option) config.fill_level = 0;
        if (option >= 2) config.reordering = "none";
        if (option >= 3) {
            config.triangular_solve = "iterative";
            config.lower_iterations = config.upper_iterations = option == 3 ? 1 : 7;
        }
        identity.systems[0].solver.local_ilu = config;
        if (option && Nexus::physicsFingerprint(identity) == original_identity) return 5;
        Nexus::LocalILU pc(config, *matrix, "qualification." + std::to_string(option));
        mfem::Vector applied(exact.Size()); pc.Mult(rhs, applied);
        if (!option) {
            mfem::Vector difference(applied); difference -= reference;
            if (norm(difference) > 1e-12 * norm(reference)) return 1;
        } else {
            mfem::Vector difference(applied); difference -= applications.back();
            if (norm(difference) < 1e-8 * norm(applied)) return 2;
        }
        applications.push_back(applied);
        mfem::GMRESSolver solve(runtime.communicator());
        solve.SetOperator(*matrix); solve.SetPreconditioner(pc);
        solve.SetRelTol(1e-11); solve.SetAbsTol(1e-13); solve.SetMaxIter(1000);
        solve.SetKDim(150); solve.SetPrintLevel(0);
        mfem::Vector answer(exact.Size()); answer = 0.; solve.Mult(rhs, answer);
        mfem::Vector residual(rhs.Size()); matrix->Mult(answer, residual); residual -= rhs;
        answer -= exact;
        const double error = norm(answer) / norm(exact), defect = norm(residual) / norm(rhs);
        if (!solve.GetConverged() || error > 1e-8 || defect > 1e-10) return 3;
        if (Nexus::Performance::enabled()) {
            const auto& samples = Nexus::Performance::samples();
            const auto key = "qualification." + std::to_string(option) + ".ilu.";
            if (samples.at(key + "setup").calls != 1 ||
                samples.at(key + "apply").calls < 2 ||
                samples.at(key + "apply").seconds < samples.at(key + "setup").seconds) return 4;
        }
        if (runtime.isRoot()) std::cout << "option=" << option << " iterations=" << solve.GetNumIterations()
            << " true_residual=" << defect << " solution_error=" << error << '\n';
    }
}
