#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/time/time_driver.hpp"
#include <cmath>
#include <iostream>
using namespace Nexus;
namespace {
struct Storage {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const{y[0]=x[0]+x[0]*x[0]*x[0];}
    MFEM_HOST_DEVICE void direction(PointInput x,PointInput dx,PointParameters,PointOutput y)const{y[0]=(1.+3.*x[0]*x[0])*dx[0];}
};
struct Mass {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const{y[0]=2.+x[0]*x[0];}
    MFEM_HOST_DEVICE void direction(PointInput x,PointInput dx,PointParameters,PointOutput y)const{y[0]=2.*x[0]*dx[0];}
};
void require(bool yes,const char* why){if(!yes)throw std::runtime_error(why);}
}
int main(int argc,char** argv){try {
    RuntimeContext runtime(argc,argv,argc>1?argv[1]:"cpu","round_robin_shared");
    MeshRegistry meshes;MeshConfig mesh;mesh.name="m";mesh.nx=4;mesh.ny=3;mesh.parallel=runtime.size()>1;meshes.create(mesh,runtime.communicator());
    FieldRegistry fields;for(const auto& name:{"T","p"}){FieldConfig f;f.name=name;f.mesh="m";f.quantity=name;f.unit="1";f.initial_value=std::string(name)=="T"?2.:7.;fields.create(f,meshes);}
    EquationDefinition d;d.fields={"T","p"};
    LocalContribution u;u.name="U";u.test_field="T";u.reads={{"T"}};u.tests={{EvaluationChannel::Value}};u.response=localResponse(Storage{});u.time_derivative=true;
    auto mass=u;mass.name="M";mass.test_field="p";mass.response=localResponse(Mass{});d.local_contributions={u,mass};
    const auto assembly=runtime.usesDevice()||runtime.size()>1?"partial":"full";
    DiscretePlan plan(d,fields,runtime,assembly);plan.snapshotExternal();plan.commitLocalStorage();plan.beginLocalStorageStep();
    mfem::Vector base,r,unused(plan.layout().algebraOffsets().Last());unused=0.;plan.setTimeDerivative(4.,unused);
    auto set=[&](double T,double p){fields.get("T").solution()=T;fields.get("p").solution()=p;plan.gather(base);plan.snapshotExternal();};
    auto check=[&](double first,double second){
        require(plan.residual(base,EvaluationPoint::NewtonBase,r),"Storage base rejected");const auto& o=plan.layout().algebraOffsets();
        mfem::Vector a(r,o[0],o[1]-o[0]),b(r,o[1],o[2]-o[1]);
        require(std::abs(runtime.sum(a.Sum())-first)<1e-10&&std::abs(runtime.sum(b.Sum())-second)<1e-10,"Stored quantity was replaced by current capacity or current iterate");
    };
    set(3.,11.);check(80.,20.);
    // Accepted, iteration snapshot and the actual BDF response history differ.
    fields.get("T").solution()=5.;fields.get("T").acceptCurrent();set(3.,11.);check(80.,20.);
    mfem::Vector dx(base.Size());dx=0.;auto* a=dx.HostWrite();const auto& offsets=plan.layout().algebraOffsets();for(int i=0;i<offsets[1];++i)a[i]=1.;dx.UseDevice(true);
    mfem::Vector j;plan.analyticAction(dx,j);mfem::Vector jt(j,0,offsets[1]),jp(j,offsets[1],offsets[2]-offsets[1]);
    require(std::abs(runtime.sum(jt.Sum())-112.)<1e-10&&std::abs(runtime.sum(jp.Sum())-24.)<1e-10,"Storage direction omitted cross-field mass");
    double best=1.;for(double h:{1e-2,1e-3,1e-4,1e-5,1e-6}){mfem::Vector plus(base),minus(base),rp,rm;plus.Add(h,dx);minus.Add(-h,dx);plan.residual(plus,EvaluationPoint::Trial,rp);plan.residual(minus,EvaluationPoint::Trial,rm);rp-=rm;rp/=2*h;rp-=j;best=std::min(best,std::sqrt(runtime.sum(rp*rp)/runtime.sum(j*j)));}
    require(best<1e-8,"Nonlinear storage FD scan failed");
    if(!runtime.usesDevice()&&runtime.size()==1){mfem::Vector matrix;plan.assembledTangent().Mult(dx,matrix);matrix-=j;require(matrix.Norml2()/j.Norml2()<2e-12,"Storage matrix/JVP mismatch");}
    // A partial commit must preserve both the old interval and accepted plane.
    StateTransaction transaction;transaction.add("plan",plan.checkpointState());transaction.add("T",fields.get("T").checkpointState());transaction.add("p",fields.get("p").checkpointState());
    set(4.,12.);plan.commitLocalStorage();fields.get("T").acceptCurrent();transaction.restore();plan.gather(base);plan.snapshotExternal();check(80.,20.);
    plan.commitLocalStorage();check(80.,20.); // Completed-step balance still uses its old history.
    const auto dir=std::filesystem::path("test-results")/("local-storage-"+std::string(argv[1])+"-"+std::to_string(runtime.size()))/("rank-"+std::to_string(runtime.rank()));std::filesystem::create_directories(dir);
    plan.saveLocalStorage(dir);plan.beginLocalStorageStep();plan.setTimeDerivative(2.,unused);set(4.,12.);check(76.,14.);
    plan.commitLocalStorage();plan.loadLocalStorage(dir);plan.setTimeDerivative(4.,unused);set(3.,11.);check(80.,20.);
    mfem::Vector steady;require(plan.steadyResidual(steady)&&steady.Norml2()==0.,"Steady residual retained accumulation");check(80.,20.);
    plan.beginLocalStorageStep();plan.setTimeDerivative(2.,unused);set(4.,12.);check(76.,14.);
    // A real spatially varying accepted response, not a uniform-only history.
    mfem::FunctionCoefficient spatial([](const mfem::Vector& x){return 1.+x[0]+2.*x[1];});fields.get("T").solution().ProjectCoefficient(spatial);plan.snapshotExternal();plan.commitLocalStorage();plan.beginLocalStorageStep();
    fields.get("T").solution()+=.25;plan.gather(base);plan.snapshotExternal();plan.setTimeDerivative(1.,unused);plan.residual(base,EvaluationPoint::NewtonBase,r);
    // Integral [(T+.25)+(T+.25)^3-T-T^3] over the unit square, E[T]=2.5,E[T²]=20/3.
    mfem::Vector row(r,0,offsets[1]);require(std::abs(runtime.sum(row.Sum())-(.25+.75*(20./3.)+.1875*2.5+.015625))<1e-10,"Spatial nonlinear storage history is not evaluated at its old quadrature values");
    auto ode=[&](bool equilibrium,bool tiny) {
        FieldRegistry state;FieldConfig f;f.name="Y";f.mesh="m";f.initial_value=1.;state.create(f,meshes);
        EquationDefinition equation;equation.fields={"Y"};equation.default_time_order=1;
        auto stored=u;stored.test_field="Y";stored.reads={{"Y"}};equation.local_contributions={stored};
        Contribution source;source.name="forcing";source.test_field="Y";source.kind=NumericalTerm::Source;source.scale=equilibrium?2.:1.;equation.contributions.push_back(source);
        if(equilibrium){Contribution reaction;reaction.name="reaction";reaction.test_field=reaction.trial_field="Y";reaction.kind=NumericalTerm::Mass;equation.contributions.push_back(reaction);}
        SystemConfig config;config.name="ode";config.type="composed";config.assembly=assembly;config.solver.type="gmres";config.solver.relative_tolerance=1.e-13;config.solver.absolute_tolerance=1.e-14;
        config.execution["newton_absolute_tolerance"]=tiny?1.e-6:1.e-11;config.execution["newton_relative_tolerance"]=1.e-12;
        auto system=buildEquationSystem(config,std::move(equation),state,runtime,true);
        TimeConfig time;time.dt=tiny?1.e-9:.25;time.final=equilibrium?1.e9:1.;time.max_steps=tiny?1:100;
        time.pseudo.enabled=equilibrium||tiny;time.pseudo.growth=2.;time.pseudo.max_dt=1.e6;
        CouplingConfig coupling;coupling.scheme="auto";coupling.field_scales["Y"]=1.;
        int checked=0;
        TimeDriver driver(runtime,time,coupling,{system.get()},{},"nonlinear-storage-ode",
            [&](const TimeState& t){if(!equilibrium&&!tiny&&t.accepted_steps>0){const auto* values=state.get("Y").solution().HostRead();for(int i=0;i<state.get("Y").solution().Size();++i)require(std::abs(values[i]+std::pow(values[i],3)-(2.+t.time))<1.e-9,"BDF1 did not difference the complete storage in an ODE");++checked;}});
        const bool success=driver.run();
        if(tiny){require(!success&&driver.state().accepted_steps==1,"Small accepted update or step limit was reported as steady success");require(driver.steadyMetrics().at("pseudo.steady_update")<1.e-8&&driver.steadyMetrics().at("pseudo.steady_residual")>.1,"Tiny-step rejection did not separate update from steady residual");}
        else if(equilibrium){require(success&&driver.steadyMetrics().at("pseudo.converged")==1.,"Growing-step pseudo-steady ODE failed");mfem::Vector error(state.get("Y").solution());error-=2.;require(error.Normlinf()<1.e-7,"Pseudo-steady ODE stopped at wrong equilibrium");}
        else require(success&&checked==4,"Nonlinear-storage BDF1 ODE did not execute four accepted steps");
    };
    ode(false,false);ode(true,false);ode(false,true);
    if(runtime.isRoot())std::cout<<"BDF1 whole-response history, cross-field direction, completed-step balance, rollback and restart passed; FD="<<best<<'\n';
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
