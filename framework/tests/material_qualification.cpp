#include "nexus/material/material.hpp"
#include "nexus/materiallibrary/providers/provider_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include "mfem.hpp"

#include <cmath>
#include <functional>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>

namespace {

void expect(bool condition, const std::string& message)
{
    if (!condition) { throw std::runtime_error(message); }
}

template <typename Function>
void expectThrows(Function&& function, const std::string& message)
{
    bool thrown = false;
    try { function(); } catch (const std::exception&) { thrown = true; }
    expect(thrown, message);
}

Nexus::PropertyBinding binding(const std::string& provider, const std::string& unit)
{
    Nexus::PropertyBinding result;
    result.key = {"thermal_conductivity", 1};
    result.unit = {unit};
    result.provider = {"material_library", provider, "1"};
    return result;
}

Nexus::MaterialDefinition material(const std::string& name, double value)
{
    Nexus::MaterialDefinition result;
    result.id = name;
    result.name = name;
    result.model = "Qualification";
    auto k = binding("material_library.constant", "W/(m K)");
    k.parameters.emplace("value", value);
    result.properties.emplace(k.key, k);
    return result;
}

double minValue(const mfem::QuadratureFunction& values)
{
    return values.Min();
}

double maxValue(const mfem::QuadratureFunction& values)
{
    return values.Max();
}

void contractTests(mfem::Mesh& mesh, const Nexus::RuntimeContext& runtime)
{
    expect(Nexus::canonicalUnit("W/(m*K)") == "W/(m K)", "SI unit normalization failed");
    expect(Nexus::canonicalUnit("kg/m^3") == "kg/m3", "mass-density SI unit rejected");
    expect(Nexus::canonicalUnit("cm") != "K", "non-SI temperature unit accepted");

    Nexus::PropertyProviderRegistry providers;
    Nexus::MaterialLibrary::registerProviders(providers);
    Nexus::MaterialCatalog catalog(&providers.descriptors);
    catalog.add(material("fuel", 3.0));
    expectThrows([&] { catalog.add(material("fuel", 4.0)); }, "duplicate material name accepted");
    auto duplicate_id = material("moderator", 0.6);
    duplicate_id.id = "fuel";
    expectThrows([&] { catalog.add(duplicate_id); }, "duplicate material id accepted");
    auto nonfinite = material("bad", 0.6);
    nonfinite.properties.begin()->second.parameters["value"] = std::numeric_limits<double>::quiet_NaN();
    expectThrows([&] { catalog.add(nonfinite); }, "non-finite material parameter accepted");

    expectThrows([&] {
        Nexus::RegionMaterialMap bad(mesh, "unknown", {{"missing", {1}}}, {"fuel"}, MPI_COMM_SELF);
    }, "unknown material map entry accepted");
    expectThrows([&] {
        Nexus::RegionMaterialMap bad(mesh, "duplicate", {{"fuel", {1, 1}}}, {"fuel"}, MPI_COMM_SELF);
    }, "duplicate material attribute accepted");
    expectThrows([&] {
        Nexus::RegionMaterialMap bad(mesh, "uncovered", {{"fuel", {1}}}, {"fuel"}, MPI_COMM_SELF);
    }, "uncovered mesh attribute accepted");

    catalog.add(material("moderator", 0.6));


    Nexus::RegionMaterialMap map(mesh, "two_materials", {{"fuel", {1}}, {"moderator", {2}}},
                                 {"fuel", "moderator"}, MPI_COMM_SELF);
    mfem::H1_FECollection fec(1, mesh.Dimension());
    mfem::FiniteElementSpace fes(&mesh, &fec);

    Nexus::MaterialPropertyCoefficient constant(fes, catalog, providers, map, nullptr,
                                                {"thermal_conductivity", 1}, &runtime);
    constant.prepare();
    const auto misses = constant.metrics().qdata_cache_misses;
    constant.prepare();
    expect(misses == 1 && constant.metrics().qdata_cache_hits == 1,
           "constant qdata cache did not reuse identical request");
    const double constant_min = minValue(constant.data());
    const double constant_max = maxValue(constant.data());
    expect(std::abs(constant_min - 0.6) < 1.0e-14 &&
           std::abs(constant_max - 3.0) < 1.0e-14,
           "constant multi-region qdata values are incorrect: min=" +
               std::to_string(constant_min) + " max=" + std::to_string(constant_max) +
               " device_min=" + std::to_string(constant.data().Min()) +
               " device_max=" + std::to_string(constant.data().Max()));

    // Qualify an actual PA consumer, not merely the command/test name.
    mfem::BilinearForm consumer(&fes);
    consumer.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
    consumer.AddDomainIntegrator(new mfem::DiffusionIntegrator(constant.coefficient()));
    expect(consumer.GetAssemblyLevel() == mfem::AssemblyLevel::PARTIAL, "PA assembly not selected");
    consumer.Assemble();
    mfem::Vector input(fes.GetVSize()), output(fes.GetVSize());
    input.UseDevice(true); output.UseDevice(true); input = 1.0;
    consumer.Mult(input, output);
    expect(output.Norml2() < 1e-12, "PA constant-field diffusion failed");

    const auto committed_identity = constant.cacheIdentity();
    constant.beginPending();
    constant.invalidate();
    constant.prepare(true);
    constant.rollbackPending();
    const double rollback_min = minValue(constant.data());
    const double rollback_max = maxValue(constant.data());
    expect(constant.cacheIdentity() == committed_identity,
           "rollback did not restore accepted cache identity");
    expect(constant.metrics().qdata_bytes_current > 0 &&
           std::abs(rollback_min - constant_min) < 1.0e-14 &&
           std::abs(rollback_max - constant_max) < 1.0e-14,
           "rollback did not restore accepted qdata: min=" + std::to_string(rollback_min) +
               " max=" + std::to_string(rollback_max));

    Nexus::MaterialDefinition dependent;
    dependent.id = dependent.name = "dependent";
    dependent.model = "Qualification";
    auto linear = binding("material_library.linear_temperature", "W/(m K)");
    linear.preferred_execution = Nexus::PropertyExecution::DeviceNative;
    linear.parameters = {{"reference_value", 2.0}, {"reference_temperature", 300.0},
                         {"temperature_coefficient", 0.001}, {"temperature_min", 250.0},
                         {"temperature_max", 500.0}};
    dependent.properties.emplace(linear.key, linear);
    Nexus::MaterialCatalog dependent_catalog(&providers.descriptors);
    dependent_catalog.add(dependent);
    Nexus::RegionMaterialMap dependent_map(mesh, "dependent", {{"dependent", {1, 2}}},
                                            {"dependent"}, MPI_COMM_SELF);
    mfem::GridFunction temperature(&fes);
    temperature = 300.0;
    Nexus::MaterialStateStore states(&providers.descriptors);
    states.bindField({"temperature", 1}, temperature, "temperature", {"K"});
    Nexus::MaterialPropertyCoefficient k(fes, dependent_catalog, providers, dependent_map,
                                         &states, {"thermal_conductivity", 1}, &runtime);
    k.prepare(true);
    expect(std::abs(minValue(k.data()) - 2.0) < 1.0e-12,
           "uniform k(T) formula failed");
    temperature = 400.0;
    states.publish({"temperature", 1});
    k.prepare();
    expect(std::abs(minValue(k.data()) - 2.2) < 1.0e-12,
           "same-time accepted state change did not invalidate k(T)");
    expect(k.metrics().state_projection_count > 0 && k.metrics().qdata_cache_misses >= 2,
           "k(T) state projection/cache miss evidence is missing");
    if (runtime.usesDevice()) {
        expect(k.metrics().device_parameter_uploads == 1,
               "DeviceNative formula parameters were uploaded more than once across state changes");
        expect(k.metrics().device_state_uploads >= 2,
               "DeviceNative accepted state was not projected/uploaded for each state revision");
        expect(k.metrics().device_control_flag_downloads >= 2,
               "DeviceNative validation control boundary was not observed");
    }
    temperature = 600.0;
    states.publish({"temperature", 1});
    expectThrows([&] { k.prepare(); }, "out-of-range temperature was accepted");

    Nexus::MaterialDefinition staged;
    staged.id = staged.name = "staged";
    staged.model = "Qualification";
    auto staged_binding = binding("material_library.staged_linear_temperature", "W/(m K)");
    staged_binding.preferred_execution = Nexus::PropertyExecution::HostStaged;
    staged_binding.host_staging = Nexus::HostStagingPoint::AcceptedStep;
    staged_binding.parameters = linear.parameters;
    staged.properties.emplace(staged_binding.key, staged_binding);
    Nexus::MaterialCatalog staged_catalog(&providers.descriptors);
    staged_catalog.add(staged);
    Nexus::RegionMaterialMap staged_map(mesh, "staged", {{"staged", {1, 2}}}, {"staged"}, MPI_COMM_SELF);
    temperature = 300.0;
    states.publish({"temperature", 1});
    Nexus::MaterialPropertyCoefficient host_staged(fes, staged_catalog, providers, staged_map,
                                                   &states, {"thermal_conductivity", 1}, &runtime);
    host_staged.beginPending();
    host_staged.prepare(true);
    expect(host_staged.execution() == Nexus::PropertyExecution::HostStaged &&
           host_staged.stagingPoint() == Nexus::HostStagingPoint::AcceptedStep &&
           host_staged.metrics().host_staging_count == 1,
           "accepted-step HostStaged path was not selected");
    expect(std::abs(minValue(host_staged.data()) - 2.0) < 1.0e-12,
           "HostStaged qdata was not populated");
    host_staged.rollbackPending();
    expect(host_staged.cacheIdentity().empty() && host_staged.data().Norml2() == 0.0,
           "HostStaged rollback did not clear an uncommitted first preparation");

    Nexus::MaterialDefinition predictor = dependent;
    auto& predictor_binding = predictor.properties.begin()->second;
    Nexus::MaterialCatalog predictor_catalog(&providers.descriptors);
    predictor_catalog.add(predictor);
    Nexus::MaterialStateStore predictor_states(&providers.descriptors);
    predictor_states.bindField({"temperature", 1}, temperature, "temperature", {"K"},
                               Nexus::StateTimeLevel::Predictor);
    Nexus::MaterialPropertyCoefficient predictor_k(fes, predictor_catalog, providers, dependent_map,
                                                   &predictor_states, {"thermal_conductivity", 1}, &runtime);
    (void)predictor_binding;
    expectThrows([&] { predictor_k.prepare(true); }, "predictor time-level was accepted");
}

} // namespace

int main(int argc, char** argv)
{
    std::string device = "cpu";
    std::string policy = "exclusive";
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--device" && i + 1 < argc) { device = argv[++i]; }
        else if (std::string(argv[i]) == "--device-policy" && i + 1 < argc) { policy = argv[++i]; }
    }
    try {
        Nexus::RuntimeContext runtime(argc, argv, device, policy);
        if (device == "cuda") expect(mfem::Device::Allows(mfem::Backend::CUDA), "CUDA backend is not actually enabled");
        mfem::Mesh mesh("examples/materials/two-layer.mesh", 1, 1);
        contractTests(mesh, runtime);
        if (runtime.isRoot()) {
            std::cout << "material_qualification ok device=" << device
                      << " actual_pa=1 policy=" << policy << " uses_device=" << runtime.usesDevice() << '\n';
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "material_qualification failed: " << error.what() << '\n';
        return 1;
    }
}
