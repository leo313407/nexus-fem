// Independent frozen-temperature diagnostic. Uses the platform eigenvalue
// driver; no criticality iteration is part of the application or its physics.
#include <nexus/Components.hpp>
#include <nexus/config/case_loader.hpp>
#include <nexus/coefficient/coefficient_registry.hpp>
#include <nexus/coupling/coupling_graph.hpp>
#include <nexus/mesh/mesh_registry.hpp>
#include <nexus/runtime/runtime_context.hpp>
#include <nexus/solver/eigenvalue_driver.hpp>
#include <nexus/system/linear_system.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>
void registerSimplifiedPWR(Nexus::Components&);
using namespace Nexus;
int main(int argc,char** argv) { try {
    auto config=CaseLoader().load(argv[1]);
    RuntimeContext runtime(argc,argv,"cpu","round_robin_shared");
    if(runtime.size()!=1)throw std::runtime_error("Frozen-file diagnostic requires MPI1");
    ComponentRegistry registry;MaterialRuntime materials;
    registry.setMaterialRuntime(&materials);Components components(registry);
    registerSimplifiedPWR(components);
    MeshRegistry meshes;for(const auto& m:config.meshes)meshes.create(m,runtime.communicator());
    materials.initialize(config,meshes.entries(),runtime.communicator());
    FieldRegistry fields;for(const auto& f:config.fields)fields.create(f,meshes);
    for(const char* name:{"Ts","Tf"}) {
        std::ifstream in(std::filesystem::path(argv[2])/(std::string(name)+".rank000000.gf"));
        if(!in)throw std::runtime_error("Missing frozen temperature field");
        mfem::GridFunction data(fields.get(name).space().GetMesh(),in);
        if(data.Size()!=fields.get(name).solution().Size())throw std::runtime_error("Frozen mesh/space mismatch");
        fields.get(name).solution()=static_cast<const mfem::Vector&>(data);fields.get(name).acceptCurrent();
    }
    fields.get("phi").solution()=1.;fields.get("C").solution()=1.;
    auto neutron=config.systems.at(0).equation,precursor=config.systems.at(1).equation;
    auto freeze=[](KernelConfig& k) {
        for(auto& item:k.bindings){item.second.time_level="current";item.second.refresh="subsolve";}
        for(auto& item:k.material_state){item.second.time_level="snapshot";item.second.refresh="subsolve";}
    };
    SystemConfig spec=config.systems.at(0);spec.name="frozen_criticality";
    spec.equation={};spec.equation.fields={"phi","C"};
    spec.composition=std::make_shared<EquationCompositionConfig>();auto& pencil=*spec.composition;
    pencil.eigenproblem=true;pencil.left.fields=pencil.right.fields=pencil.normalization.fields={"phi","C"};
    // A=[L+a,0;-beta F,lambda], B=[(1-beta)F,lambda;0,0].
    // The Q0 precursor projection is retained, so no continuum elimination
    // error is confused with a failure of the discrete critical state.
    for(int i:{0,1}){auto k=neutron.kernels.at(i);freeze(k);pencil.left.kernels.push_back(k);}
    for(int i:{0,1}){auto k=precursor.kernels.at(i);k.name="precursor_"+k.name;freeze(k);pencil.left.kernels.push_back(k);}
    pencil.left.boundary_conditions=neutron.boundary_conditions;
    for(int i:{2,3}){auto k=neutron.kernels.at(i);freeze(k);k.scale=-k.scale;pencil.right.kernels.push_back(k);}
    KernelConfig weight;weight.name="unit_flux_integral";weight.type="source";weight.test_field="phi";weight.coefficient.type="constant";weight.coefficient.value=1.;
    pencil.normalization.kernels.push_back(weight);pencil.normalization_value=1.;
    spec.execution.clear();spec.solver.relative_tolerance=1e-13;spec.solver.absolute_tolerance=1e-15;
    CouplingGraph coupling;coupling.bindFields(fields);CoefficientRegistry coefficients(config.coefficients);
    auto system=registry.buildSystem(spec,fields,runtime,coupling,coefficients);
    SolveConfig::Eigenvalue options;options.max_iterations=3000;options.eigenvalue_tolerance=1e-11;options.residual_tolerance=1e-11;
    CouplingConfig schedule;schedule.scheme="sequential";
    EigenvalueDriver driver(runtime,options,schedule,{system.get()},{});
    if(!driver.run())throw std::runtime_error("Frozen criticality diagnostic did not converge");
    std::cout<<std::setprecision(17);
    for(const auto& item:system->diagnostics())if(item.first.find("eigen")!=std::string::npos)std::cout<<item.first<<"="<<item.second<<"\n";
    std::cout<<"Frozen-temperature two-field criticality diagnostic passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
