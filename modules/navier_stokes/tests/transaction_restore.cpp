#include "nexus/navier_stokes/navier_transient_system.hpp"
#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/time/time_driver.hpp"
#include "../../../tests/sdk/advanced/lifecycle.hpp"
#include <iostream>
using namespace Nexus;
using namespace Nexus::ExternalExample;
namespace {
void check(bool value,const char* label){if(!value)throw std::runtime_error(label);}
class TrialObserver final:public TransientSystem {
public:
    explicit TrialObserver(std::unique_ptr<NavierTransientSystem> model):model_(std::move(model)){}
    const std::string& name()const override{return model_->name();}
    const std::string& actualAssembly()const override{return model_->actualAssembly();}
    const std::string& solverType()const override{return model_->solverType();}
    const std::string& preconditionerType()const override{return model_->preconditionerType();}
    const SolveStatistics& statistics()const override{return model_->statistics();}
    std::vector<Field*> fields()const override{return model_->fields();}
    std::map<std::string,double> diagnostics()const override{return model_->diagnostics();}
    std::unique_ptr<StateSnapshot> checkpointState()override{return model_->checkpointState();}
    void setupTime(const TimeState& s)override{model_->setupTime(s);}
    bool beginStep(const TimeState& s)override{const bool ok=model_->beginStep(s);accepted_.clear();for(auto* f:fields())accepted_.push_back(f->acceptedTrueDofs());return ok;}
    bool advanceStep(TimeState& s)override{const bool ok=model_->advanceStep(s);int i=0;for(auto* f:fields()){mfem::Vector old(f->acceptedTrueDofs());old-=accepted_[i++];check(old.Normlinf()<1e-13,"Navier trial rebound or changed Accepted source");}return ok;}
    void acceptStep(const TimeState& s)override{model_->acceptStep(s);}
    void commitStep(const TimeState& s)override{model_->commitStep(s);}
    void rejectStep(const TimeState& s)override{model_->rejectStep(s);}
    void rollbackStep(const TimeState& s)override{model_->rollbackStep(s);}
    void saveState(const std::filesystem::path& p)const override{model_->saveState(p);}
    void loadState(const std::filesystem::path& p,const TimeState& s)override{model_->loadState(p,s);}
private:std::unique_ptr<NavierTransientSystem> model_;std::vector<mfem::Vector> accepted_;
};
std::vector<mfem::Vector> run(RuntimeContext& runtime,bool inject) {
    MeshRegistry meshes;FieldRegistry fields;MeshConfig mesh;mesh.name="mesh";mesh.nx=mesh.ny=2;mesh.parallel=true;meshes.create(mesh,runtime.communicator());
    for(const auto& name:{"velocity","pressure","T"}){FieldConfig f;f.name=name;f.mesh="mesh";f.family="H1";f.order=std::string(name)=="T"?1:2;f.components=std::string(name)=="velocity"?2:1;f.initial_value=std::string(name)=="T"?2:0;fields.create(f,meshes);}
    CouplingGraph graph;SystemConfig flow;flow.name="flow";flow.type="navier";flow.equation.fields={"velocity","pressure"};flow.parameters={{"exact_solution",std::string("navier_mms")}};flow.execution={{"bdf_order",2.0}};flow.solver.max_iterations=1000;flow.solver.mass_relative_tolerance=flow.solver.pressure_relative_tolerance=flow.solver.helmholtz_relative_tolerance=1e-12;
    TrialObserver navier(std::make_unique<NavierTransientSystem>(flow,fields,runtime,graph));
    auto fault=std::make_shared<Fault>();if(inject){fault->phase="commit";fault->member=0;fault->rank=runtime.size()-1;fault->step=1;}
    auto physical=std::make_shared<MemberModel>("physical",fields.get("T"),runtime,0,fault);SystemConfig cfg;cfg.name="physical";cfg.assembly=runtime.usesDevice()?"partial":"full";cfg.equation.fields={"T"};cfg.solver.type="gmres";cfg.solver.relative_tolerance=1e-12;
    auto other=buildEquationSystem(cfg,declareMember(physical,10),fields,runtime,true);auto schedule=DependencySchedule::build({{"flow",{"flow"},false},{"physical",{"physical"},false}},{});
    TimeConfig time;time.initial=0;time.final=2e-4;time.dt=1e-4;time.max_steps=4;CouplingConfig coupling;coupling.scheme="auto";
    TimeDriver driver(runtime,time,coupling,{&navier,other.get()},{},"navier-state",{},&schedule);
    if(inject){check(!driver.run(),"Late physical commit fault did not reject");check(driver.state().accepted_steps==1,"Navier partial commit published step");}
    check(driver.run(),"Navier state/retry failed");check(driver.state().accepted_steps==2,"Navier retry lost BDF history");
    std::vector<mfem::Vector> result;for(auto& f:fields.entries())result.push_back(mfem::Vector(f.second->solution()));return result;
}
}
int main(int argc,char** argv){try{RuntimeContext runtime(argc,argv,argc>1?argv[1]:"cpu","round_robin_shared");const auto reference=run(runtime,false),retried=run(runtime,true);for(std::size_t i=0;i<reference.size();++i){mfem::Vector d(retried[i]);d-=reference[i];check(runtime.max(d.Normlinf())<1e-10,"Navier physical/history rollback differs from continuous run");}if(runtime.isRoot())std::cout<<"NAVIER_TRANSACTION_ACCEPTED same-owner trial views, Accepted, late commit recovery and BDF2 retry"<<std::endl;return 0;}catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}}
