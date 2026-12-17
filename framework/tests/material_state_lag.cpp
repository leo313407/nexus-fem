#include "nexus/material/material.hpp"
#include "nexus/materiallibrary/providers/provider_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void require(bool condition, const std::string& message)
{
    if (!condition) throw std::runtime_error(message);
}

Nexus::MaterialDefinition makeMaterial(const std::string& provider, Nexus::PropertyExecution execution,
                                       Nexus::HostStagingPoint staging = Nexus::HostStagingPoint::AcceptedStep)
{
    Nexus::MaterialDefinition material;
    material.id = material.name = "state_dependent";
    material.model = "IndependentStateLag";
    Nexus::PropertyBinding binding;
    binding.key = {"thermal_conductivity", 1};
    binding.unit = {"W/(m K)"};
    binding.provider = {"material_library", provider, "1"};
    binding.preferred_execution = execution;
    if (execution == Nexus::PropertyExecution::HostStaged) binding.host_staging = staging;
    binding.parameters = {
        {"reference_value", 2.0},
        {"reference_temperature", 300.0},
        {"temperature_coefficient", 0.001},
        {"temperature_min", 250.0},
        {"temperature_max", 1000.0},
    };
    material.properties.emplace(binding.key, binding);
    return material;
}

mfem::GridFunction solve(mfem::Mesh& mesh, mfem::FiniteElementSpace& fes, mfem::Coefficient& k, bool partial,
                         const mfem::GridFunction* previous = nullptr, double dt = 0.1)
{
    mfem::BilinearForm form(&fes);
    if (partial) form.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    const auto& rule = mfem::MassIntegrator::GetRule(*fes.GetTypicalFE(), *fes.GetTypicalFE(),
                                                    *mesh.GetTypicalElementTransformation());
    auto* diffusion = new mfem::DiffusionIntegrator(k);
    diffusion->SetIntRule(&rule);
    form.AddDomainIntegrator(diffusion);
    mfem::ConstantCoefficient inverse_dt(1.0 / dt);
    if (previous) form.AddDomainIntegrator(new mfem::MassIntegrator(inverse_dt));
    mfem::LinearForm rhs(&fes);
    rhs = 0.0;
    mfem::Array<int> essential(mesh.bdr_attributes.Max());
    essential = 0;
    if (essential.Size() >= 2) { essential[0] = 1; essential[1] = 1; }
    mfem::FunctionCoefficient boundary([](const mfem::Vector& x) {
        return x[0] < 0.2 ? 400.0 : 300.0;
    });
    mfem::GridFunction solution(&fes);
    solution = 0.0;
    solution.ProjectBdrCoefficient(boundary, essential);
    mfem::Array<int> ess_tdof;
    fes.GetEssentialTrueDofs(essential, ess_tdof);
    form.Assemble();
    rhs.Assemble();
    if (previous) {
        mfem::BilinearForm mass(&fes);
        if (partial) mass.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        mass.AddDomainIntegrator(new mfem::MassIntegrator(inverse_dt));
        mass.Assemble();
        mass.Finalize();
        mass.Mult(*previous, rhs);
    }
    mfem::OperatorPtr A;
    mfem::Vector X, B;
    form.FormLinearSystem(ess_tdof, solution, rhs, A, X, B);
    mfem::CGSolver cg;
    cg.SetRelTol(1.0e-13);
    cg.SetAbsTol(1.0e-13);
    cg.SetMaxIter(1000);
    cg.SetPrintLevel(0);
    cg.SetOperator(*A);
    cg.Mult(B, X);
    require(cg.GetConverged(), "state-lag diffusion solve did not converge");
    form.RecoverFEMSolution(X, rhs, solution);
    return solution;
}

double relativeL2(const mfem::GridFunction& a, const mfem::GridFunction& b)
{
    mfem::GridFunction delta(a);
    delta = a;
    delta -= b;
    mfem::ConstantCoefficient zero(0.0);
    return delta.ComputeL2Error(zero) / std::max(1.0, a.ComputeL2Error(zero));
}

void compareQData(const mfem::QuadratureFunction& native, const mfem::QuadratureFunction& staged,
                  const mfem::QuadratureFunction& temperature)
{
    const double* native_values = native.HostRead();
    const double* staged_values = staged.HostRead();
    const double* temperature_values = temperature.HostRead();
    require(native.Size() == staged.Size() && native.Size() == temperature.Size(),
            "state-lag quadrature layouts differ");
    double max_error = 0.0;
    for (int i = 0; i < native.Size(); ++i) {
        const double expected = 2.0 * (1.0 + 0.001 * (temperature_values[i] - 300.0));
        max_error = std::max(max_error, std::abs(native_values[i] - expected) / std::abs(expected));
        max_error = std::max(max_error, std::abs(staged_values[i] - expected) / std::abs(expected));
    }
    require(max_error <= 1.0e-12,
            "independent k(T) quadrature formula mismatch: " + std::to_string(max_error));
}

} // namespace

int main(int argc, char** argv)
{
    std::string device = "cpu";
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string(argv[i]) == "--device") device = argv[++i];
    }
    try {
        Nexus::RuntimeContext runtime(argc, argv, device, "round_robin_shared");
        mfem::Mesh mesh("examples/materials/two-layer.mesh", 1, 1);
        mfem::H1_FECollection fec(1, mesh.Dimension());
        mfem::FiniteElementSpace fes(&mesh, &fec);

        Nexus::RegionMaterialMap map(mesh, "state_lag", {{"state_dependent", {1, 2}}},
                                     {"state_dependent"}, MPI_COMM_SELF);
        Nexus::PropertyProviderRegistry providers;
        Nexus::MaterialLibrary::registerProviders(providers);
        Nexus::MaterialCatalog native_catalog(&providers.descriptors);
        native_catalog.add(makeMaterial("material_library.linear_temperature", Nexus::PropertyExecution::DeviceNative));
        Nexus::MaterialCatalog staged_catalog(&providers.descriptors);
        staged_catalog.add(makeMaterial("material_library.staged_linear_temperature",
                                        Nexus::PropertyExecution::HostStaged));
        mfem::GridFunction temperature(&fes);
        Nexus::MaterialStateStore states(&providers.descriptors);
        states.bindField({"temperature", 1}, temperature, "temperature", {"K"},
                         Nexus::StateTimeLevel::Accepted);
        Nexus::MaterialPropertyCoefficient native(fes, native_catalog, providers, map, &states,
                                                   {"thermal_conductivity", 1}, &runtime);
        Nexus::MaterialPropertyCoefficient staged(fes, staged_catalog, providers, map, &states,
                                                   {"thermal_conductivity", 1}, &runtime);
        mfem::QuadratureSpace qspace(mesh,
            mfem::MassIntegrator::GetRule(*fes.GetTypicalFE(), *fes.GetTypicalFE(),
                                           *mesh.GetTypicalElementTransformation()));
        mfem::QuadratureFunction temperature_q(qspace);
        std::vector<mfem::GridFunction> native_solutions;
        std::vector<mfem::GridFunction> staged_solutions;
        const std::vector<std::function<double(const mfem::Vector&)>> profiles = {
            [](const mfem::Vector&) { return 300.0; },
            [](const mfem::Vector& x) { return 300.0 + 100.0 * x[0]; },
            [](const mfem::Vector& x) { return 350.0 + 50.0 * x[0]; },
        };
        for (std::size_t step = 0; step < profiles.size(); ++step) {
            mfem::FunctionCoefficient profile(profiles[step]);
            temperature.ProjectCoefficient(profile);
            states.publish({"temperature", 1});
            temperature_q.ProjectGridFunction(temperature);
            native.prepare(step == 0);
            staged.beginPending();
            staged.prepare(true);
            staged.commitPending();
            compareQData(native.data(), staged.data(), temperature_q);
            if (step > 0) {
                const double* values = native.data().HostRead();
                double min_value = values[0], max_value = values[0];
                for (int i = 1; i < native.data().Size(); ++i) {
                    min_value = std::min(min_value, values[i]);
                    max_value = std::max(max_value, values[i]);
                }
                require(max_value - min_value > 1.0e-3,
                        "non-uniform temperature did not produce non-uniform k(T)");
            }
            native_solutions.push_back(solve(mesh, fes, native.coefficient(), runtime.usesDevice()));
            staged_solutions.push_back(solve(mesh, fes, staged.coefficient(), runtime.usesDevice()));
            require(relativeL2(native_solutions.back(), staged_solutions.back()) <= 1.0e-8,
                    "DeviceNative and HostStaged differ at the same prescribed state");
        }
        mfem::Vector changed(native_solutions[2]);
        changed -= native_solutions[1];
        require(changed.Norml2() / std::max(1.0, native_solutions[2].Norml2()) > 1.0e-8,
                "changing accepted k(T) did not change the diffusion solution");
        require(native.metrics().state_projection_count >= profiles.size() &&
                staged.metrics().host_staging_count >= profiles.size(),
                "accepted-step state/staging evidence is incomplete");
        // Two actual accepted backward-Euler steps. The independent reference
        // constructs qpoint k from its own previous solution, never from the
        // material result. Deliberately large dt makes an accidental current-
        // step coefficient or a permanently frozen initial coefficient visible.
        mfem::FunctionCoefficient initial([](const mfem::Vector& x) { return 400.0 - 100.0*x[0]; });
        temperature.ProjectCoefficient(initial);
        mfem::GridFunction reference(&fes), staged_previous(&fes);
        reference = temperature;
        staged_previous = temperature;
        double max_lag_error = 0.0;
        double first_k_norm = 0.0;
        for (int step = 0; step < 2; ++step) {
            states.publish({"temperature", 1});
            native.beginPending();
            staged.beginPending();
            native.prepare();
            staged.prepare();
            mfem::QuadratureFunction reference_q(qspace);
            reference_q.ProjectGridFunction(reference);
            double* values = reference_q.HostReadWrite(); // independent test oracle only
            for (int q = 0; q < reference_q.Size(); ++q)
                values[q] = 2.0*(1.0+0.001*(values[q]-300.0));
            mfem::QuadratureFunctionCoefficient reference_k(reference_q);
            mfem::GridFunction expected = solve(mesh, fes, reference_k, runtime.usesDevice(), &reference, 0.4);
            mfem::GridFunction next_native = solve(mesh, fes, native.coefficient(), runtime.usesDevice(), &temperature, 0.4);
            mfem::GridFunction next_staged = solve(mesh, fes, staged.coefficient(), runtime.usesDevice(), &staged_previous, 0.4);
            const double error = std::max(relativeL2(expected, next_native), relativeL2(expected, next_staged));
            max_lag_error = std::max(max_lag_error, error);
            require(error <= 1.0e-8, "independent lagged BE time-level field mismatch");
            if (step == 0) first_k_norm = native.data().Norml2();
            else require(std::abs(native.data().Norml2()-first_k_norm)>1.0e-6,
                         "second BE step consumed frozen initial conductivity");
            temperature = next_native;
            staged_previous = next_staged;
            reference = expected;
            native.commitPending();
            staged.commitPending();
        }
        if (runtime.isRoot()) {
            std::cout << "material_state_lag ok device=" << device
                      << " uses_device=" << runtime.usesDevice()
                      << " assembly=" << (runtime.usesDevice() ? "partial" : "full")
                      << " prescribed_profiles=" << profiles.size()
                      << " accepted_steps=2 max_lag_relative_l2=" << max_lag_error
                      << " native_state_projections=" << native.metrics().state_projection_count
                      << " staged_count=" << staged.metrics().host_staging_count
                      << " native_parameter_uploads=" << native.metrics().device_parameter_uploads
                      << "\n";
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "material_state_lag failed: " << error.what() << '\n';
        return 1;
    }
}
