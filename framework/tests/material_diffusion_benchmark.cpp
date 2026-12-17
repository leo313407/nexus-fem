#include "nexus/material/material.hpp"
#include "nexus/materiallibrary/providers/provider_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include "mfem.hpp"
#include <mpi.h>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#ifdef MFEM_USE_CUDA
#include <cuda_runtime.h>
#endif

namespace {
using Clock = std::chrono::steady_clock;
void synchronizeDevice() {
#ifdef MFEM_USE_CUDA
    if (mfem::Device::Allows(mfem::Backend::CUDA)) {
        const auto error=cudaDeviceSynchronize();
        if(error!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
    }
#endif
}

struct Result {
    double property = 0.0;
    double assembly = 0.0;
    double solve = 0.0;
    double total = 0.0;
    int iterations = 0;
    double rel_l2 = 0.0;
    double left_flux = 0.0;
    double right_flux = 0.0;
};

void require(bool ok, const std::string& message)
{
    if (!ok) throw std::runtime_error(message);
}

Nexus::MaterialDefinition makeMaterial(const std::string& name, double k)
{
    Nexus::MaterialDefinition material;
    material.id = material.name = name;
    material.model = "IndependentDiffusionReference";
    Nexus::PropertyBinding binding;
    binding.key = {"thermal_conductivity", 1};
    binding.unit = {"W/(m K)"};
    binding.provider = {"material_library", "material_library.constant", "1"};
    binding.preferred_execution = Nexus::PropertyExecution::DeviceNative;
    binding.parameters.emplace("value", k);
    material.properties.emplace(binding.key, binding);
    return material;
}

Result solve(mfem::Mesh& mesh, mfem::FiniteElementSpace& fes,
             mfem::Coefficient& coefficient, bool partial,
             mfem::GridFunction& solution, mfem::Coefficient& exact,
             double q1, double q2)
{
    synchronizeDevice(); const auto total_start = Clock::now();
    mfem::BilinearForm form(&fes);
    if (partial) form.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    form.AddDomainIntegrator(new mfem::DiffusionIntegrator(coefficient));
    mfem::LinearForm rhs(&fes);
    rhs = 0.0;
    mfem::Array<int> essential(mesh.bdr_attributes.Max());
    essential = 0;
    if (essential.Size() >= 2) { essential[0] = 1; essential[1] = 1; }
    mfem::FunctionCoefficient boundary([](const mfem::Vector& x) {
        return x[0] < 0.2 ? 400.0 : 300.0;
    });
    solution = 0.0;
    solution.ProjectBdrCoefficient(boundary, essential);
    mfem::Array<int> ess_tdof;
    fes.GetEssentialTrueDofs(essential, ess_tdof);

    synchronizeDevice(); const auto assembly_start = Clock::now();
    rhs.Assemble();
    form.Assemble();
    mfem::OperatorPtr A;
    mfem::Vector X, B;
    form.FormLinearSystem(ess_tdof, solution, rhs, A, X, B);
    synchronizeDevice(); const double assembly = std::chrono::duration<double>(Clock::now() - assembly_start).count();

    mfem::CGSolver cg;
    cg.SetRelTol(1.0e-13);
    cg.SetAbsTol(1.0e-13);
    cg.SetMaxIter(1000);
    cg.SetPrintLevel(0);
    std::unique_ptr<mfem::Solver> smoother;
    smoother = std::make_unique<mfem::OperatorJacobiSmoother>(form, ess_tdof);
    if (smoother) cg.SetPreconditioner(*smoother);
    cg.SetOperator(*A);
    synchronizeDevice(); const auto solve_start = Clock::now();
    cg.Mult(B, X);
    synchronizeDevice(); const double solve_seconds = std::chrono::duration<double>(Clock::now() - solve_start).count();
    require(cg.GetConverged(), "independent diffusion CG did not converge");
    form.RecoverFEMSolution(X, rhs, solution);
    synchronizeDevice();
    const double total = std::chrono::duration<double>(Clock::now()-total_start).count();

    const double q = (400.0 - 300.0) / (0.4 / q1 + 0.6 / q2);
    const double ti = 400.0 - q * 0.4 / q1;
    mfem::FunctionCoefficient analytic([=](const mfem::Vector& x) {
        return x[0] <= 0.4 ? 400.0 - q * x[0] / q1 : ti - q * (x[0] - 0.4) / q2;
    });
    const double error = solution.ComputeL2Error(analytic);
    // Normalize by the physical L2 norm of the independent analytic
    // reference, not by an arbitrary temperature scale.  This keeps the
    // acceptance criterion tied to the plan's relative-L2 requirement.
    mfem::FunctionCoefficient zero([](const mfem::Vector&) { return 0.0; });
    mfem::GridFunction exact_projection(&fes);
    exact_projection.ProjectCoefficient(analytic);
    const double exact_norm = exact_projection.ComputeL2Error(zero);
    mfem::Vector grad;
    double left_flux = 0.0, right_flux = 0.0;
    for (int e = 0; e < mesh.GetNE(); ++e) {
        auto* tr = mesh.GetElementTransformation(e);
        mfem::IntegrationPoint ip;
        ip.Set2(0.5, 0.5);
        tr->SetIntPoint(&ip);
        solution.GetGradient(*tr, grad);
        const bool left=mesh.GetAttribute(e)==1;
        const double flux = -(left ? q1 : q2) * grad[0];
        // Retain the worst error in each region, not a favorable final element.
        auto& stored=left?left_flux:right_flux;
        if (e==0 || std::abs(flux-q)>std::abs(stored-q) || stored==0.) stored=flux;
    }
    Result result;
    result.total = total;
    result.assembly = assembly;
    result.solve = solve_seconds;
    result.iterations = cg.GetNumIterations();
    result.rel_l2 = error / std::max(1.0, exact_norm);
    result.left_flux = left_flux;
    result.right_flux = right_flux;
    return result;
}

int argValue(int argc, char** argv, const std::string& key, int fallback)
{
    for (int i = 1; i + 1 < argc; ++i) if (argv[i] == key) return std::stoi(argv[i + 1]);
    return fallback;
}
std::string argString(int argc, char** argv, const std::string& key, const std::string& fallback)
{
    for (int i = 1; i + 1 < argc; ++i) if (argv[i] == key) return argv[i + 1];
    return fallback;
}

} // namespace

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    try {
        const std::string device = argString(argc, argv, "--device", "cpu");
        const std::string assembly = argString(argc, argv, "--assembly", "full");
        const int repeats = argValue(argc, argv, "--repeats", 5);
        require(repeats >= 5, "--repeats must be at least five");
        auto runtime = std::make_unique<Nexus::RuntimeContext>(argc, argv, device, "round_robin_shared");
        synchronizeDevice(); const auto setup_start=Clock::now();
        mfem::Mesh mesh("examples/materials/two-layer.mesh", 1, 1);
        const int refine=argValue(argc,argv,"--refine",0);
        for(int r=0;r<refine;++r) mesh.UniformRefinement();
        mfem::H1_FECollection fec(1, mesh.Dimension());
        mfem::FiniteElementSpace fes(&mesh, &fec);

        Nexus::PropertyProviderRegistry providers;
        Nexus::MaterialLibrary::registerProviders(providers);
        Nexus::MaterialCatalog catalog(&providers.descriptors);
        catalog.add(makeMaterial("layer1", 3.0));
        catalog.add(makeMaterial("layer2", 0.6));

        Nexus::RegionMaterialMap map(mesh, "independent_two_layer",
                                     {{"layer1", {1}}, {"layer2", {2}}},
                                     {"layer1", "layer2"}, MPI_COMM_SELF);
        Nexus::MaterialPropertyCoefficient material_k(
            fes, catalog, providers, map, nullptr, {"thermal_conductivity", 1}, runtime.get());
        material_k.prepare(true);
        synchronizeDevice(); const double material_setup=std::chrono::duration<double>(Clock::now()-setup_start).count();
        const auto baseline_setup_start=Clock::now();
        mfem::QuadratureFunction baseline_q(material_k.data().GetSpace());
        auto* values=baseline_q.HostWrite();
        const auto* qs=baseline_q.GetSpace();
        for(int e=0;e<mesh.GetNE();++e)
            for(int j=0;j<qs->GetIntRule(e).GetNPoints();++j) values[qs->Offset(e)+j]=mesh.GetAttribute(e)==1?3.:.6;
        const auto upload_start=Clock::now();
        baseline_q.Read(runtime->usesDevice()); synchronizeDevice();
        const double baseline_transfer=std::chrono::duration<double>(Clock::now()-upload_start).count();
        const double baseline_setup=std::chrono::duration<double>(Clock::now()-baseline_setup_start).count();
        mfem::QuadratureFunctionCoefficient baseline_k(baseline_q);
        mfem::GridFunction material_solution(&fes), baseline_solution(&fes);
        mfem::FunctionCoefficient exact([](const mfem::Vector&) { return 0.0; });

        // One warmup is excluded from the reported samples.  The baseline uses
        // independently filled, analytically equivalent per-region qdata.
        // Both use the same discrete operator and Jacobi/CG algorithm.
        (void)solve(mesh, fes, material_k.coefficient(), assembly == "partial",
                    material_solution, exact, 3.0, 0.6);
        (void)solve(mesh, fes, baseline_k, assembly == "partial",
                    baseline_solution, exact, 3.0, 0.6);
        std::vector<Result> material_results, baseline_results;
        material_results.reserve(repeats);
        baseline_results.reserve(repeats);
        for (int i = 0; i < repeats; ++i) {
            // Static constant normal path: cache hits, not forced reevaluation.
            synchronizeDevice(); const auto property_start = Clock::now();
            material_k.prepare(); synchronizeDevice();
            const double property = std::chrono::duration<double>(Clock::now() - property_start).count();
            auto result = solve(mesh, fes, material_k.coefficient(), assembly == "partial",
                                material_solution, exact, 3.0, 0.6);
            result.property = property;
            material_results.push_back(result);
            std::cout << std::setprecision(17) << "sample path=material index=" << i
                << " property="<<property<<" assembly="<<result.assembly<<" solve="<<result.solve
                <<" total="<<(property+result.total)<<" iterations="<<result.iterations<<'\n';
            result.property = 0.0;
            auto baseline = solve(mesh, fes, baseline_k, assembly == "partial",
                                  baseline_solution, exact, 3.0, 0.6);
            baseline_results.push_back(baseline);
            std::cout << "sample path=baseline index="<<i<<" property=0 assembly="<<baseline.assembly
                <<" solve="<<baseline.solve<<" total="<<baseline.total<<" iterations="<<baseline.iterations<<'\n';
        }
        const auto median = [](std::vector<double> values) {
            std::sort(values.begin(), values.end());
            return values[values.size() / 2];
        };
        std::vector<double> mt, ma, ms, bt, ba, bs;
        for (const auto& r : material_results) { mt.push_back(r.property + r.total); ma.push_back(r.assembly); ms.push_back(r.solve); }
        for (const auto& r : baseline_results) { bt.push_back(r.total); ba.push_back(r.assembly); bs.push_back(r.solve); }
        const auto& mlast = material_results.back();
        const auto& blast = baseline_results.back();
        mfem::Vector field_delta(material_solution);
        field_delta -= baseline_solution;
        const double field_difference = field_delta.Norml2();
        const double analytic_q = 88.23529411764706;
        require(mlast.rel_l2 <= 1.0e-8, "independent two-layer diffusion temperature error exceeded 1e-8");
        require(std::abs(mlast.left_flux - analytic_q) <= 1.0e-8 &&
                std::abs(mlast.right_flux - analytic_q) <= 1.0e-8 &&
                std::abs(mlast.left_flux - mlast.right_flux) <= 1.0e-8,
                "independent two-layer diffusion flux continuity failed");
        require(field_difference <= 1.0e-10, "precomputed qdata baseline differs from material solve");
        require((assembly=="partial") || !runtime->usesDevice(),"CUDA qualification requires PA");
        require(!runtime->usesDevice() || mfem::Device::Allows(mfem::Backend::CUDA),"CUDA backend not enabled");
        struct rusage usage{};getrusage(RUSAGE_SELF,&usage);
        if (runtime->isRoot()) {
            std::cout << std::setprecision(17)
                      << "material_diffusion_benchmark device=" << device
                      << " assembly=" << assembly
                      << " refine="<<refine<<" elements="<<mesh.GetNE()<<" dofs="<<fes.GetTrueVSize()
                      <<" material_setup="<<material_setup<<" baseline_qdata_setup="<<baseline_setup
                      <<" baseline_setup_upload_wall="<<baseline_transfer<<" rss_peak_kib="<<usage.ru_maxrss
                      <<" cuda_allows="<<mfem::Device::Allows(mfem::Backend::CUDA)<<" actual_pa="<<(assembly=="partial")
                      << " repeats=" << repeats
                      << " uses_device=" << runtime->usesDevice() << '\n'
                      << "material_median_property=" << median([&] { std::vector<double> v; for (const auto& r : material_results) v.push_back(r.property); return v; }())
                      << " material_median_assembly=" << median(ma)
                      << " material_median_solve=" << median(ms)
                      << " material_median_total=" << median(mt)
                      << " baseline_median_assembly=" << median(ba)
                      << " baseline_median_solve=" << median(bs)
                      << " baseline_median_total=" << median(bt)
                      << " iterations=" << mlast.iterations
                      << " rel_l2=" << mlast.rel_l2
                      << " flux_left=" << mlast.left_flux
                      << " flux_right=" << mlast.right_flux
                      << " field_difference=" << field_difference
                      << " provider_evaluations="<<material_k.metrics().property_batch_evaluations
                      << " parameter_uploads=" << material_k.metrics().device_parameter_uploads
                      << " state_uploads=" << material_k.metrics().device_state_uploads
                      << '\n';
        }
        runtime.reset();
        MPI_Finalize();
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "material_diffusion_benchmark failed: " << error.what() << '\n';
        MPI_Finalize();
        return 1;
    }
}
