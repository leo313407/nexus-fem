#include "nexus/material/material.hpp"
#include "nexus/materiallibrary/providers/provider_registry.hpp"
#include "mfem/general/forall.hpp"
#include <cmath>
#include <iostream>
#include <functional>
#include <limits>
#include <sys/resource.h>
#ifdef MFEM_USE_CUDA
#include <cuda_runtime.h>
#include <cuda_profiler_api.h>
#endif
using namespace Nexus;
namespace {
int checks = 0;
void check(bool ok, const std::string& label) { if (!ok) throw std::runtime_error(label); ++checks; }
void rejects(const std::function<void()>& fn, const std::string& text) {
    try { fn(); } catch (const std::exception& e) {
        check(std::string(e.what()).find(text) != std::string::npos, "wrong rejection: " + std::string(e.what()) + " expected " + text); return;
    }
    throw std::runtime_error("missing rejection: " + text);
}
MaterialDefinition material(std::string name, bool dependent = false, bool staged = false) {
    MaterialDefinition d; d.id=d.name=std::move(name); d.model="contracts";
    PropertyBinding b; b.key={"thermal_conductivity",1}; b.unit={"W/(m K)"};
    b.provider={"material_library", dependent ? (staged ? "material_library.staged_linear_temperature" : "material_library.linear_temperature") :
        (staged ? "material_library.staged_constant" : "material_library.constant"), "1"};
    b.preferred_execution=staged ? PropertyExecution::HostStaged : PropertyExecution::DeviceNative;
    if (staged) b.host_staging=dependent ? HostStagingPoint::AcceptedStep : HostStagingPoint::Setup;
    b.parameters=dependent ? std::map<std::string,double>{{"reference_value",2},{"reference_temperature",300},{"temperature_coefficient",.001},{"temperature_min",250},{"temperature_max",500}} : std::map<std::string,double>{{"value",3}};
    d.properties.emplace(b.key,b);return d;
}
void sync() {
#ifdef MFEM_USE_CUDA
    if (mfem::Device::Allows(mfem::Backend::CUDA)) { auto e=cudaDeviceSynchronize(); if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e)); }
#endif
}
void serialTests(RuntimeContext& runtime, bool profile) {
    PropertyProviderRegistry p; MaterialLibrary::registerProviders(p);
    p.descriptors.add(StateDescriptor{{"unrelated",1},{"1"}});
    rejects([&]{p.descriptors.add(StateDescriptor{{"temperature",1},{"cm"}});},"Conflicting state descriptor");
    rejects([&]{p.descriptors.add(PropertyDescriptor{{"thermal_conductivity",1},{"K"}});},"Conflicting property descriptor");
    // The MaterialLibrary now exposes both the generic and regression constant
    // providers, so an unqualified "constant" reference is intentionally
    // ambiguous.  Production bindings must identify their provider library.
    auto proto=p.resolve({"material_library","material_library.constant","1"}); check(proto->name()=="material_library.constant","qualified provider resolution");
    check(proto->clone().get()!=proto.get(),"provider factory instance isolation");
    rejects([&]{p.resolve({"other","constant","1"});},"Unknown material property provider");
    MaterialCatalog cat(&p.descriptors);
    auto addbad=[&](MaterialDefinition d,const std::string& text){rejects([&]{cat.add(d);},text);};
    auto d=material("bad"); d.id="";addbad(d,"id and name");
    d=material("bad"); d.name="";addbad(d,"id and name");
    d=material("bad"); d.properties.begin()->second.unit={"cm"};addbad(d,"SI unit");
    d=material("bad"); d.properties.begin()->second.key={"other",1};addbad(d,"Conflicting material property descriptor");
    d=material("bad"); auto binding=d.properties.begin()->second;d.properties.clear();binding.key={"unknown",1};d.properties[binding.key]=binding;addbad(d,"Unknown material property descriptor");
    d=material("bad"); d.properties.begin()->second.parameters["value"]=std::numeric_limits<double>::infinity();addbad(d,"Non-finite material parameter");
    d=material("bad"); d.phase="gas";addbad(d,"phase is not allowed");
    d=material("bad");d.reference_composition=CompositionSpec{};d.reference_composition->components={{"a",.6},{"b",.3}};addbad(d,"sum to one");
    d.reference_composition->components={{"a",.5},{"a",.5}};addbad(d,"composition component");
    d.reference_composition->components={{"a",1.1},{"b",-.1}};addbad(d,"composition component");
    d.reference_composition->components={{"a",std::numeric_limits<double>::quiet_NaN()}};addbad(d,"composition component");
    d=material("k",true);d.reference_composition=CompositionSpec{};d.reference_composition->components={{"a",.5},{"b",.5}};cat.add(d);
    auto fingerprint=cat.fingerprint(); MaterialCatalog same(&p.descriptors);d.revision=999;std::reverse(d.reference_composition->components.begin(),d.reference_composition->components.end());same.add(d);
    check(fingerprint==same.fingerprint(),"persistent identity depends on revision or component order");
    cat.freeze();rejects([&]{cat.add(material("late"));},"immutable");
    mfem::Mesh mesh("examples/materials/two-layer.mesh",1,1);
    mfem::H1_FECollection fec(1,2);mfem::FiniteElementSpace fes(&mesh,&fec);
    RegionMaterialMap map(mesh,"m",{{"k",{1,2}}},{"k"},MPI_COMM_SELF);
    mfem::GridFunction T(&fes);T=300.;MaterialStateStore states(&p.descriptors);states.bindField({"temperature",1},T,"T",{"K"});
    states.bindUniform({"unrelated",1},1.,"other",{"1"});
    rejects([&]{states.bindUniform({"unknown",1},1.,"x",{"1"});},"Unknown material state descriptor");
    rejects([&]{states.bindUniform({"temperature",1},1.,"",{"K"});},"state source");
    rejects([&]{states.bindUniform({"temperature",1},1.,"x",{"cm"});},"SI unit");
    rejects([&]{states.bindUniform({"temperature",1},std::numeric_limits<double>::infinity(),"x",{"K"});},"Non-finite");
    MaterialPropertyCache cache;
    auto k=cache.acquire(fes,cat,p,map,&states,{"thermal_conductivity",1},&runtime);
    auto consumer2=cache.acquire(fes,cat,p,map,&states,{"thermal_conductivity",1},&runtime);
    check(k==consumer2,"multiple consumers did not share handle");auto* coeff=&k->coefficient();
    k->prepare();consumer2->prepare();check(k->metrics().property_batch_evaluations==1,"multiple consumers recomputed provider");
    states.publish({"unrelated",1});k->prepare();check(k->metrics().property_batch_evaluations==1,"unrelated state invalidated property");
    T=400.;states.publish({"temperature",1});k->prepare();check(std::abs(k->data().Min()-2.2)<1e-12,"same-time temperature change ignored");
    check(&k->coefficient()==coeff,"coefficient address changed after refresh");
    auto signature=k->cacheIdentity();mfem::GridFunction T2(&fes);T2=300.;states.bindField({"temperature",1},T2,"T",{"K"});k->prepare();
    check(signature!=k->cacheIdentity() && std::abs(k->data().Min()-2.)<1e-12,"same source different field reused cache");
    MaterialStateStore other(&p.descriptors);other.bindUniform({"temperature",1},350.,"uniform",{"K"});
    auto ku=cache.acquire(fes,cat,p,map,&other,{"thermal_conductivity",1},&runtime);ku->prepare();check(ku!=k && std::abs(ku->data().Min()-2.1)<1e-12,"uniform state or source isolation");
    mfem::QuadratureFunction buffer(k->data());buffer=375.;other.bindQuadrature({"temperature",1},buffer,"coupled",{"K"},StateTimeLevel::Accepted,true);ku->prepare();check(std::abs(ku->data().Min()-2.15)<1e-12,"coupling quadrature view not consumed");
    other.beginPending();auto before=other.signature({"temperature",1});other.publish({"temperature",1});other.rollbackPending();check(other.signature({"temperature",1})==before,"pending state revision was committed on rollback");
    auto generation=other.generation();other.restoreGeneration(17);check(other.generation()>17 && other.generation()>generation,"restored generation not advanced");
    for (const auto& request : std::vector<PropertyRequest>{[] {PropertyRequest r;r.rank=1;return r;}(), [] {PropertyRequest r;r.location="face";return r;}(), [] {PropertyRequest r;r.location="region_average";return r;}(), [] {PropertyRequest r;r.time_level=StateTimeLevel::CurrentNonlinear;return r;}()})
        rejects([&]{MaterialPropertyCoefficient bad(fes,cat,p,map,&states,{"thermal_conductivity",1},&runtime,request);},"scalar volume accepted");
    mfem::IntegrationRule ir(mfem::IntRules.Get(mfem::Geometry::SQUARE,3));
    mfem::IntegrationRule shifted(ir);shifted.IntPoint(0).x+=.001;
    PropertyRequest r1,r2;r1.integration_rule=&ir;r2.integration_rule=&shifted;
    auto a=cache.acquire(fes,cat,p,map,&states,{"thermal_conductivity",1},&runtime,r1);
    auto b=cache.acquire(fes,cat,p,map,&states,{"thermal_conductivity",1},&runtime,r2);a->prepare();b->prepare();
    check(a!=b && a->cacheIdentity()!=b->cacheIdentity(),"same-size different integration rules aliased");
    std::shared_ptr<MaterialPropertyCoefficient> owned;
    { mfem::IntegrationRule temporary(ir); PropertyRequest rr;rr.integration_rule=&temporary;
      owned=cache.acquire(fes,cat,p,map,&states,{"thermal_conductivity",1},&runtime,rr);
      check(owned==a,"equal integration rule contents failed to reuse handle"); }
    owned->invalidate();owned->prepare();check(owned->data().Norml2()>0.,"integration rule did not outlive caller storage");owned.reset();
    auto keep=a->data().Norml2();a.reset();check(cache.liveEntries()>=1 && b->data().Norml2()>0 && keep>0,"live handle storage was evicted");
    a.reset();b.reset();ku.reset();consumer2.reset();k.reset();check(cache.liveEntries()==0,"weak factory retained dead qdata");
    // Space and geometry generations: qdata/coefficient addresses remain stable.
    k=cache.acquire(fes,cat,p,map,&states,{"thermal_conductivity",1},&runtime);k->prepare();auto identity=k->cacheIdentity();
    fes.SetRelaxedHpConformity(false);T.Update();T2.Update();T=300.;T2=300.;k->prepare();check(identity!=k->cacheIdentity(),"space generation did not invalidate qdata");
    identity=k->cacheIdentity();mesh.NodesUpdated();k->prepare();check(identity!=k->cacheIdentity(),"geometry generation did not invalidate qdata");
    mfem::Mesh foreign("examples/materials/two-layer.mesh",1,1);mfem::FiniteElementSpace foreignfes(&foreign,&fec);
    rejects([&]{MaterialPropertyCoefficient bad(foreignfes,cat,p,map,&states,{"thermal_conductivity",1},&runtime);},"mesh mismatch");
    mfem::GridFunction foreignT(&foreignfes);foreignT=300.;other.bindField({"temperature",1},foreignT,"foreign",{"K"});
    rejects([&]{MaterialPropertyCoefficient bad(fes,cat,p,map,&other,{"thermal_conductivity",1},&runtime);bad.prepare();},"mesh mismatch");
    auto bindingBad=[&](std::function<void(PropertyBinding&)> change,const std::string& error,PropertyRequest req=PropertyRequest{}){
        MaterialCatalog badcat(&p.descriptors);auto m=material("k");change(m.properties.begin()->second);badcat.add(m);
        MaterialPropertyCoefficient bad(fes,badcat,p,map,nullptr,{"thermal_conductivity",1},&runtime,req);
        rejects([&]{bad.prepare();},error);check(bad.data().Norml2()==0.,"failed preparation left live qdata");
    };
    bindingBad([](auto& b){b.parameters["value"]=-1.;},"validation");
    bindingBad([](auto& b){b.parameters["value"]=0.;},"validation");
    bindingBad([](auto& b){b.parameter_units["value"]={"K"};},"unit does not match");
    bindingBad([](auto& b){b.valid_range=NumericRange{4,5};},"validation");
    bindingBad([](auto& b){b.host_staging=HostStagingPoint::Setup;},"Staging is only valid");
    PropertyRequest pa;pa.partial_assembly=true;
    bindingBad([](auto& b){b.preferred_execution=PropertyExecution::HostOnly;},"HostOnly",pa);
    MaterialCatalog staged(&p.descriptors);staged.add(material("k",false,true));
    MaterialPropertyCoefficient sk(fes,staged,p,map,nullptr,{"thermal_conductivity",1},&runtime);sk.prepare();
    for(int i=0;i<10;++i)sk.prepare();check(sk.metrics().host_staging_count==1,"setup staged constant recomputed");
    // Long-running accepted-state refresh + rho*cp projection + PA consumer.
    MaterialCatalog capacity(&p.descriptors);auto c=material("k");auto cb=c.properties.begin()->second;
    cb.key={"mass_density",1};cb.unit={"kg/m3"};cb.parameters["value"]=2.;c.properties[cb.key]=cb;
    cb.key={"specific_heat_capacity",1};cb.unit={"J/(kg K)"};cb.parameters["value"]=3.;c.properties[cb.key]=cb;capacity.add(c);
    MaterialPropertyCoefficient rho(fes,capacity,p,map,nullptr,{"mass_density",1},&runtime), cp(fes,capacity,p,map,nullptr,{"specific_heat_capacity",1},&runtime);
    rho.prepare();cp.prepare();mfem::ProductCoefficient product(rho.coefficient(),cp.coefficient());mfem::QuadratureFunction C(k->data());product.Project(C);check(std::abs(C.Min()-6.)<1e-12,"rho*cp projection failed");
    mfem::Vector x(fes.GetVSize()),y(fes.GetVSize());x.UseDevice(true);y.UseDevice(true);x=1.;
    auto consume=[&]{mfem::BilinearForm form(&fes);form.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);auto* integ=new mfem::DiffusionIntegrator(k->coefficient());integ->SetIntRule(&k->data().GetSpace()->GetIntRule(0));form.AddDomainIntegrator(integ);form.Assemble();form.Mult(x,y);};
    states.bindField({"temperature",1},T,"T",{"K"});T=300.;states.publish({"temperature",1});k->prepare();consume();sync();
    const auto uploads=k->metrics().device_parameter_uploads;size_t freeBefore=0,total=0,lowest=0;
#ifdef MFEM_USE_CUDA
    if(runtime.usesDevice()){cudaMemGetInfo(&freeBefore,&total);lowest=freeBefore;if(profile)cudaProfilerStart();}
#endif
    for(int step=0;step<1000;++step){T += .01;states.publish({"temperature",1});k->prepare();rho.prepare();cp.prepare();product.Project(C);consume();
#ifdef MFEM_USE_CUDA
        if(runtime.usesDevice() && step%100==0){sync();size_t f=0;cudaMemGetInfo(&f,&total);lowest=std::min(lowest,f);}
#endif
    }
    sync();
#ifdef MFEM_USE_CUDA
    if(runtime.usesDevice() && profile)cudaProfilerStop();
#endif
    check(k->metrics().device_parameter_uploads==uploads,"state-only hotloop reuploaded formula parameters");
    check(cache.liveEntries()==1,"long-running cache grew with revisions");
    check(std::abs(k->data().Min()-2.02)<1e-11,"long-running temperature not consumed");
    check(freeBefore==0 || freeBefore-lowest<8*1024*1024,"device memory grows with revisions");
    struct rusage usage{};getrusage(RUSAGE_SELF,&usage);
    std::cout<<"contracts serial checks="<<checks<<" hot_steps=1000 parameter_uploads_after_warmup="<<(k->metrics().device_parameter_uploads-uploads)
        <<" qdata_bytes="<<k->metrics().qdata_bytes_current<<" device_free_sampled_drop="<<(freeBefore-lowest)<<" rss_peak_kib="<<usage.ru_maxrss<<" actual_pa=1 cuda_allows="<<mfem::Device::Allows(mfem::Backend::CUDA)<<"\n";
    // Topology is immutable during a run: explicitly reject and require complete rebuilding.
    mesh.UniformRefinement();rejects([&]{k->prepare();},"mesh generation changed");
    mfem::Mesh empty(2,0,0,0,2);mfem::FiniteElementSpace emptyfes(&empty,&fec);
    RegionMaterialMap emptyMap(empty,"empty",{}, {},MPI_COMM_SELF);MaterialPropertyCoefficient emptyK(emptyfes,cat,p,emptyMap,nullptr,{"thermal_conductivity",1},&runtime);emptyK.prepare();check(emptyK.data().Size()==0,"empty batch invalid");
}
void parallelTests(RuntimeContext& runtime){
    PropertyProviderRegistry p;MaterialLibrary::registerProviders(p);MaterialCatalog cat(&p.descriptors);cat.add(material("a"));cat.add(material("b"));
    mfem::Mesh serial("examples/materials/two-layer.mesh",1,1);for(int e=0;e<serial.GetNE();++e)serial.GetElement(e)->SetAttribute(e?19:7);serial.SetAttributes();
    mfem::ParMesh mesh(runtime.communicator(),serial);mfem::H1_FECollection fec(1,2);mfem::ParFiniteElementSpace fes(&mesh,&fec);
    RegionMaterialMap map(mesh,"distributed",{{"a",{7}},{"b",{19}}},{"a","b"},runtime.communicator());
    MaterialPropertyCoefficient k(fes,cat,p,map,nullptr,{"thermal_conductivity",1},&runtime);k.prepare();check(k.data().Min()==3.,"MPI local material batch failed");
    rejects([&]{RegionMaterialMap bad(mesh,"uncovered",{{"a",{7}}},{"a"},runtime.communicator());},"Collective material map validation");
    rejects([&]{RegionMaterialMap bad(mesh,"absent",{{"a",{7,19,55}}},{"a"},runtime.communicator());},"Collective material map validation");
    rejects([&]{RegionMaterialMap bad(mesh,"boundary-only",{{"a",{7,19,3}}},{"a"},runtime.communicator());},"Collective material map validation");
    if(runtime.isRoot())std::cout<<"contracts mpi ranks="<<runtime.size()<<" local_missing_material_legal=1 attributes=7,19 partial_assembly_consumer_in_serial_suite=1 shared_single_gpu="<<runtime.usesDevice()<<"\n";
}
}
int main(int argc,char**argv){try{std::string device="cpu";bool profile=false;for(int i=1;i<argc;++i){if(std::string(argv[i])=="--device" && i+1<argc)device=argv[++i];else if(std::string(argv[i])=="--profile")profile=true;}
    RuntimeContext runtime(argc,argv,device,"round_robin_shared");check(device!="cuda" || mfem::Device::Allows(mfem::Backend::CUDA),"CUDA backend not enabled");
    if(runtime.size()==1)serialTests(runtime,profile);else parallelTests(runtime);
    std::cout<<"material_contracts passed checks="<<checks<<"\n";return 0;
}catch(const std::exception&e){std::cerr<<"material_contracts failed: "<<e.what()<<"\n";return 1;}}
