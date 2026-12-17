#include "nexus/material/material.hpp"
#include "nexus/materiallibrary/providers/provider_registry.hpp"
#include "mfem.hpp"
#include <mpi.h>
#include <cassert>
#include <cmath>
#include <iostream>

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    try {
        mfem::Mesh mesh("examples/materials/two-layer.mesh", 1, 1);
        Nexus::PropertyProviderRegistry providers; Nexus::MaterialLibrary::registerProviders(providers);
        Nexus::MaterialCatalog catalog(&providers.descriptors);
        Nexus::MaterialDefinition a; a.id="a"; a.name="a"; a.model="RegressionFuel";
        a.properties[{"thermal_conductivity",1}]={{"thermal_conductivity",1},{"W/(m K)"},{"material_library","material_library.constant","1"},{{"value",1.0}}};
        Nexus::MaterialDefinition b=a; b.id="b"; b.name="b"; b.properties[{"thermal_conductivity",1}].parameters["value"]=10.0;
        catalog.add(a); catalog.add(b);

        Nexus::RegionMaterialMap map(mesh,"m",{{"a",{1}},{"b",{2}}},{"a","b"},MPI_COMM_SELF);
        mfem::H1_FECollection fec(1,2); mfem::FiniteElementSpace fes(&mesh,&fec);
        Nexus::MaterialPropertyCoefficient k(fes,catalog,providers,map,nullptr,{"thermal_conductivity",1});
        k.prepare(); auto first=k.metrics().qdata_cache_misses; k.prepare(); assert(k.metrics().qdata_cache_hits==1);
        assert(first==1 && std::isfinite(k.data().Norml2()));
        const auto committed_identity = k.cacheIdentity();
        const double committed_norm = k.data().Norml2();
        k.beginPending();
        k.invalidate();
        k.prepare(true);
        k.rollbackPending();
        assert(k.cacheIdentity() == committed_identity);
        assert(std::abs(k.data().Norml2() - committed_norm) < 1.0e-14);
        auto linear=providers.resolve({"material_library", "material_library.linear_temperature", "1"}); Nexus::PropertyBinding binding; binding.parameters={{"reference_value",2.0},{"reference_temperature",300.0},{"temperature_coefficient",0.001}};
        assert(std::abs(linear->evaluate(400,binding)-2.2)<1e-12);

        Nexus::MaterialCatalog staged_catalog(&providers.descriptors);
        Nexus::MaterialDefinition staged;
        staged.id = staged.name = "staged";
        staged.model = "RegressionStaged";
        Nexus::PropertyBinding staged_binding;
        staged_binding.key = {"thermal_conductivity", 1};
        staged_binding.unit = {"W/(m K)"};
        staged_binding.provider = {"material_library", "material_library.staged_linear_temperature", "1"};
        staged_binding.preferred_execution = Nexus::PropertyExecution::HostStaged;
        staged_binding.host_staging = Nexus::HostStagingPoint::AcceptedStep;
        staged_binding.parameters = {{"reference_value", 2.0}, {"reference_temperature", 300.0},
                                     {"temperature_coefficient", 0.001}, {"temperature_min", 250.0},
                                     {"temperature_max", 1000.0}};
        staged.properties.emplace(staged_binding.key, staged_binding);
        staged_catalog.add(staged);
        Nexus::RegionMaterialMap staged_map(mesh, "staged", {{"staged", {1, 2}}}, {"staged"}, MPI_COMM_SELF);
        mfem::GridFunction temperature(&fes);
        temperature = 200.0;
        Nexus::MaterialStateStore states(&providers.descriptors);
        states.bindField({"temperature", 1}, temperature, "temperature", {"K"});
        Nexus::MaterialPropertyCoefficient staged_k(fes, staged_catalog, providers, staged_map,
                                                    &states, {"thermal_conductivity", 1});
        staged_k.beginPending();
        bool failed = false;
        try { staged_k.prepare(true); } catch (const std::exception&) { failed = true; }
        if (!failed) {
            throw std::runtime_error("HostStaged failure was not raised");
        }
        staged_k.rollbackPending();
        assert(staged_k.cacheIdentity().empty());
        assert(staged_k.data().Norml2() == 0.0);
        if (true) std::cout << "material_platform ok\n";
    } catch (...) { MPI_Finalize(); throw; }
    MPI_Finalize(); return 0;
}
