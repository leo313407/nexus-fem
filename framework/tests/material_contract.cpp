#include "nexus/equation/scalar_product.hpp"
#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/material/scalar_material_response.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <functional>

using namespace Nexus;
namespace {
struct DualLaw {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters p,PointOutput y)const {
        y[0]=p[0]*(1+p[1]*(x[0]-p[3]))*(1+p[2]*(x[1]-p[4]));
    }
    MFEM_HOST_DEVICE void direction(PointInput x,PointInput dx,PointParameters p,PointOutput y)const {
        const double kT=p[0]*p[1]*(1+p[2]*(x[1]-p[4]));
        const double kp=p[0]*p[2]*(1+p[1]*(x[0]-p[3]));y[0]=kT*dx[0]+kp*dx[1];
    }
};
struct Identity {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const {y[0]=x[0];}
    MFEM_HOST_DEVICE void direction(PointInput,PointInput dx,PointParameters,PointOutput y)const {y[0]=dx[0];}
};
std::shared_ptr<ScalarMaterialResponse> law(DerivativeCapability cap=DerivativeCapability::Analytic) {
    return std::make_shared<ScalarMaterialResponse>(std::vector<QuantityContract>{
        {"temperature","temperature","K","Scalar temperature"},{"pressure","pressure","Pa","Scalar pressure"}},
        QuantityContract{"conductivity","thermal_conductivity","W/(m K)","Qualification material"},
        ScalarMaterialResponse::Data{cap==DerivativeCapability::Unavailable?valueOnlyResponse(DualLaw{},{2,.2,.1,1,2}):localResponse(DualLaw{},{2,.2,.1,1,2}),"test.dual@1"},cap);
}
std::map<std::string,MaterialStateConfig> bindings(std::string t="current",std::string p="current") {
    std::map<std::string,MaterialStateConfig> out;out["temperature"].field="T";out["temperature"].unit="K";out["temperature"].time_level=t;
    out["pressure"].field="p";out["pressure"].unit="Pa";out["pressure"].time_level=p;return out;
}
EquationDefinition equation(MaterialUse use,bool value=false,bool both=true) {
    EquationDefinition d;d.fields=both?std::vector<std::string>{"T","p"}:std::vector<std::string>{"T"};
    LocalContribution c;c.name="material_flux";c.test_field="T";c.affine=true;c.materials={std::move(use)};
    if(value){c.tests={{EvaluationChannel::Value}};c.response=localResponse(Identity{});}
    else {c.reads={{"T",EvaluationChannel::Gradient,0},{"T",EvaluationChannel::Gradient,1}};c.tests={{EvaluationChannel::Gradient,0},{EvaluationChannel::Gradient,1}};c.response=scalarGradientProductResponse(2);}
    d.local_contributions.push_back(std::move(c));return d;
}
void require(bool ok,const std::string& what){if(!ok)throw std::runtime_error(what);}
void rejects(const std::function<void()>& f,const std::string& expected){bool ok=false;try{f();}catch(const std::exception& e){ok=std::string(e.what()).find(expected)!=std::string::npos;if(!ok)throw;}require(ok,"Missing rejection: "+expected);}
double relative(const mfem::Vector& a,const mfem::Vector& b,const RuntimeContext& r) {mfem::Vector diff(a);diff-=b;return std::sqrt(r.sum(diff*diff))/std::max(1.,std::sqrt(r.sum(b*b)));}
}
int main(int argc,char** argv) {
    try {
        const std::string device=argc>1?argv[1]:"cpu";RuntimeContext runtime(argc,argv,device,"round_robin_shared");
        std::map<std::string,double> evidence;MeshRegistry meshes;MeshConfig mesh;mesh.name="mesh";mesh.nx=3;mesh.ny=2;mesh.parallel=runtime.size()>1;meshes.create(mesh,runtime.communicator());
        FieldRegistry fields;
        for(const auto& name:{"T","p"}){FieldConfig f;f.name=name;f.mesh="mesh";f.order=2;f.quantity=std::string(name)=="T"?"temperature":"pressure";f.unit=std::string(name)=="T"?"K":"Pa";f.initial_value=std::string(name)=="T"?1:2;fields.create(f,meshes);}
        auto material=law();auto use=bindScalarMaterial("k",material,bindings(),fields);auto d=equation(use);
        {auto described=d;described.accepted_metrics.emplace("observed_k",equation(use,true).local_contributions.front());auto reads=describeDependencies(described,"test");bool found=false;for(const auto& read:reads)found=found||(read.phase=="observation"&&read.origin=="material"&&read.input=="k.pressure");require(found,"Material observation dependency was dropped");}
        const auto assembly=runtime.usesDevice()||runtime.size()>1?"partial":"full";
        DiscretePlan plan(d,fields,runtime,assembly);mfem::FunctionCoefficient temperature([](const mfem::Vector& x){return 2+x[0]+.15*x[1];});
        mfem::FunctionCoefficient pressure([](const mfem::Vector& x){return 3+.2*x[0]-.1*x[1];});
        fields.get("T").solution().ProjectCoefficient(temperature);fields.get("p").solution().ProjectCoefficient(pressure);
        mfem::Vector base;plan.gather(base);const int nT=plan.layout().algebraOffsets()[1];
        {
            auto observer_material=law();auto observation=equation(bindScalarMaterial("observed",observer_material,bindings(),fields),true);
            EquationDefinition observed;observed.fields={"T","p"};observed.accepted_metrics["only_observer"]=observation.local_contributions.front();
            DiscretePlan observer(observed,fields,runtime,assembly);observer.accept(base,false);
            const double original=observer.acceptedMetrics().at("only_observer");auto checkpoint=observer.checkpointState();
            observer_material->replace({localResponse(DualLaw{},{4,.2,.1,1,2}),"observer.edited"});observer.accept(base,false);
            require(std::abs(observer.acceptedMetrics().at("only_observer")/original-2)<2e-12,"Observer material edit did not affect actual values");
            checkpoint->restore();observer.snapshotExternal();observer.accept(base,false);
            evidence["observer_only_material_restore_error"]=std::abs(observer.acceptedMetrics().at("only_observer")/original-1);
            require(evidence["observer_only_material_restore_error"]<2e-12,"Observer-only material escaped transaction rollback");
        }
        for(int mode=0;mode<3;++mode){mfem::Vector direction(base.Size());auto* v=direction.HostWrite();
            for(int i=0;i<direction.Size();++i)v[i]=((mode==0&&i>=nT)||(mode==1&&i<nT))?0:std::sin(.37*(i+1+runtime.rank()));direction.UseDevice(true);
            mfem::Vector r,jvp;require(plan.residual(base,EvaluationPoint::NewtonBase,r),"Invalid base");plan.analyticAction(direction,jvp);
            evidence["block_action_norm_"+std::to_string(mode)]=std::sqrt(runtime.sum(jvp*jvp));require(evidence["block_action_norm_"+std::to_string(mode)]>1e-5,"Missing diagonal/cross action");
            double best=1;for(double eps:{1e-4,1e-5,1e-6,1e-7}){mfem::Vector plus(base),minus(base),rp,rm;plus.Add(eps,direction);minus.Add(-eps,direction);require(plan.residual(plus,EvaluationPoint::Trial,rp)&&plan.residual(minus,EvaluationPoint::Trial,rm),"Invalid difference trial");rp-=rm;rp/=2*eps;const double error=relative(rp,jvp,runtime);best=std::min(best,error);evidence["fd_"+std::to_string(mode)+"_"+std::to_string(eps)]=error;}
            require(best<1e-7,"Material direction finite difference failed");evidence["best_direction_error_"+std::to_string(mode)]=best;
            mfem::Vector after;plan.analyticAction(direction,after);require(relative(after,jvp,runtime)<1e-13,"Trial contaminated base");
            if(runtime.size()==1&&!runtime.usesDevice()){mfem::Vector matrix;plan.assembledTangent().Mult(direction,matrix);const double e=relative(matrix,jvp,runtime);evidence["matrix_jvp_error_"+std::to_string(mode)]=e;require(e<2e-12,"Assembled material tangent disagrees with JVP");}
        }
        // Make the actual three sources deliberately unequal. Value weak
        // pairing has unit integral, so sum(residual_T) equals the material.
        fields.get("T").solution()=3;fields.get("p").solution()=4;
        for(const auto& level:{"current","snapshot","accepted"}) {
            auto value_def=equation(bindScalarMaterial("k",material,bindings(level,level),fields),true);DiscretePlan value_plan(value_def,fields,runtime,assembly);
            mfem::Vector state;value_plan.gather(state);auto* a=state.HostWrite();for(int i=0;i<state.Size();++i)a[i]=i<nT?7:9;state.UseDevice(true);
            value_plan.snapshotExternal();fields.get("T").solution()=30;fields.get("p").solution()=40;
            mfem::Vector value;require(value_plan.residual(state,EvaluationPoint::NewtonBase,value),"Source material residual invalid");double local=0;for(int i=0;i<nT;++i)local+=value.HostRead()[i];const double actual=runtime.sum(local);
            const double expected=std::string(level)=="current"?7.48:std::string(level)=="snapshot"?3.36:2.;evidence["source_"+std::string(level)]=actual;require(std::abs(actual-expected)<2e-12,"Wrong actual material source: "+std::string(level));
            fields.get("T").solution()=3;fields.get("p").solution()=4;
        }
        // The first-batch gap was specifically GROUP-EXTERNAL Accepted.
        // Keep p outside the unknown vector and distinguish it from its live
        // value and subsolve snapshot, then prove publication/restoration.
        for(const auto& layer:{"accepted","snapshot"}) {
            auto external_def=equation(bindScalarMaterial("k",material,bindings("current",layer),fields),true,false);
            DiscretePlan external_plan(external_def,fields,runtime,assembly);mfem::Vector state(nT);state=7;
            external_plan.snapshotExternal();fields.get("T").solution()=30;fields.get("p").solution()=40;
            auto observe=[&](){mfem::Vector value;external_plan.residual(state,EvaluationPoint::NewtonBase,value);double sum=0;for(int i=0;i<nT;++i)sum+=value.HostRead()[i];return runtime.sum(sum);};
            const double expected=std::string(layer)=="accepted"?4.4:5.28;const std::string key="external_"+std::string(layer);
            evidence[key]=observe();require(std::abs(evidence[key]-expected)<2e-12,"Group-external source was replaced by a live/snapshot field");
            if(std::string(layer)=="accepted") {
                const auto saved=fields.get("p").checkpointAccepted();external_plan.snapshotExternal();require(std::abs(observe()-4.4)<2e-12,"Subsolve refresh changed group-external Accepted");
                fields.get("p").acceptCurrent();external_plan.snapshotExternal();evidence["external_accepted_published"]=observe();require(std::abs(evidence["external_accepted_published"]-21.12)<2e-11,"External Accepted failed to refresh after publication");
                fields.get("p").restoreAccepted(saved);external_plan.snapshotExternal();evidence["external_accepted_restored"]=observe();require(std::abs(evidence["external_accepted_restored"]-4.4)<2e-12,"External Accepted cache survived restoration");
            }
            fields.get("T").solution()=3;fields.get("p").solution()=4;
        }
        auto accepted_def=equation(bindScalarMaterial("k",material,bindings("accepted","accepted"),fields));DiscretePlan accepted_plan(accepted_def,fields,runtime,assembly);
        mfem::Vector r,delta(base.Size()),accepted_action;delta.Randomize(44+runtime.rank());delta.UseDevice(true);accepted_plan.residual(base,EvaluationPoint::NewtonBase,r);accepted_plan.analyticAction(delta,accepted_action);
        EquationDefinition reference;reference.fields={"T","p"};Contribution diffusion;diffusion.name="constant_diffusion";diffusion.test_field=diffusion.trial_field="T";diffusion.kind=NumericalTerm::Diffusion;diffusion.attribute_values={2};reference.contributions.push_back(diffusion);
        DiscretePlan constant_plan(reference,fields,runtime,assembly);mfem::Vector reference_action;constant_plan.analyticAction(delta,reference_action);evidence["accepted_retains_gradient_direction_error"]=relative(accepted_action,reference_action,runtime);require(evidence["accepted_retains_gradient_direction_error"]<2e-12,"Accepted material removed current gradient direction");
        // No implicit zero derivative; explicitly frozen inputs remain usable.
        rejects([&]{DiscretePlan invalid(equation(bindScalarMaterial("k",law(DerivativeCapability::Unavailable),bindings(),fields)),fields,runtime,assembly);},"requires analytic derivative");
        DiscretePlan frozen_without_derivative(equation(bindScalarMaterial("k",law(DerivativeCapability::Unavailable),bindings("snapshot","snapshot"),fields)),fields,runtime,assembly);
        frozen_without_derivative.residual(base,EvaluationPoint::NewtonBase,r);frozen_without_derivative.analyticAction(delta,reference_action);require(runtime.sum(reference_action*reference_action)>1e-6,"Explicit freeze removed physical derivative");
        rejects([&]{DiscretePlan invalid(equation(use,false,false),fields,runtime,assembly);},"not a group unknown");
        auto wrong=bindings();wrong["temperature"].unit="C";rejects([&]{bindScalarMaterial("k",material,wrong,fields);},"unit/component");
        wrong=bindings();wrong["temperature"].component=1;rejects([&]{bindScalarMaterial("k",material,wrong,fields);},"unit/component");
        wrong=bindings();wrong["temperature"].source="different";rejects([&]{bindScalarMaterial("k",material,wrong,fields);},"Ambiguous direct field source");
        wrong=bindings();wrong["temperature"].field="absent";rejects([&]{bindScalarMaterial("k",material,wrong,fields);},"Unknown field");
        wrong=bindings();wrong["temperature"].refresh="accepted";rejects([&]{bindScalarMaterial("k",material,wrong,fields);},"refresh conflicts");
        wrong=bindings();wrong["extra"]=wrong.at("pressure");rejects([&]{bindScalarMaterial("k",material,wrong,fields);},"Unknown material input");
        FieldConfig wrong_space;wrong_space.name="vector";wrong_space.mesh="mesh";wrong_space.family="RT";wrong_space.quantity="temperature";wrong_space.unit="K";fields.create(wrong_space,meshes);wrong=bindings();wrong["temperature"].field="vector";rejects([&]{bindScalarMaterial("k",material,wrong,fields);},"space/component");
        FieldConfig wrong_unit;wrong_unit.name="celsius";wrong_unit.mesh="mesh";wrong_unit.quantity="temperature";wrong_unit.unit="C";fields.create(wrong_unit,meshes);wrong=bindings();wrong["temperature"].field="celsius";rejects([&]{bindScalarMaterial("k",material,wrong,fields);},"Field unit");
        // The declaration remains H1, but a borrowed RT space is physically
        // vector-valued even though its GetVDim() is one. Check the actual FE.
        {
            FieldRegistry borrowed;
            for(const auto& name:{"T","p"}){auto f=fields.get(name).descriptor();borrowed.create(f,meshes);}
            auto& p=borrowed.get("p");mfem::RT_FECollection rt(1,2);std::unique_ptr<mfem::FiniteElementSpace> space;
            if(p.isParallel())space=std::make_unique<mfem::ParFiniteElementSpace>(dynamic_cast<mfem::ParMesh*>(p.space().GetMesh()),&rt);
            else space=std::make_unique<mfem::FiniteElementSpace>(p.space().GetMesh(),&rt);
            std::shared_ptr<mfem::GridFunction> value;
            if(p.isParallel())value=std::make_shared<mfem::ParGridFunction>(dynamic_cast<mfem::ParFiniteElementSpace*>(space.get()));else value=std::make_shared<mfem::GridFunction>(space.get());
            *value=4;p.bindExternal(*value,value);
            rejects([&]{bindScalarMaterial("k",material,bindings(),borrowed);},"space/component mismatch");
            evidence["actual_external_space_rejected"]=1;
        }
        // Definition edits invalidate an established base; restore advances the
        // data epoch too. Both JVP and explicit tangent demand a fresh base.
        plan.residual(base,EvaluationPoint::NewtonBase,r);mfem::Vector original_action;plan.analyticAction(delta,original_action);auto old=material->checkpoint();const auto revision=material->revision();material->replace({localResponse(DualLaw{},{3,.2,.1,1,2}),"test.dual@edited"});require(material->revision()!=revision,"Material edit did not revise data");
        rejects([&]{plan.analyticAction(delta,reference_action);},"base unavailable or stale");plan.residual(base,EvaluationPoint::NewtonBase,r);plan.analyticAction(delta,reference_action);mfem::Vector expected_edit(original_action);expected_edit*=1.5;evidence["material_edit_action_error"]=relative(reference_action,expected_edit,runtime);require(evidence["material_edit_action_error"]<2e-12,"Edited material values were not refreshed");material->replace(old);rejects([&]{plan.analyticAction(delta,reference_action);},"base unavailable or stale");plan.residual(base,EvaluationPoint::NewtonBase,r);evidence["material_revision_restored"]=material->revision()!=revision;plan.analyticAction(delta,reference_action);evidence["material_restore_action_error"]=relative(reference_action,original_action,runtime);require(evidence["material_restore_action_error"]<2e-12,"Restored material reused edited data");
        auto& p=fields.get("p");const auto accepted_old=p.checkpointAccepted(),accepted_T_old=fields.get("T").checkpointAccepted();
        auto accepted_value=[&](){DiscretePlan v(equation(bindScalarMaterial("k",material,bindings("accepted","accepted"),fields),true),fields,runtime,assembly);mfem::Vector value;v.residual(base,EvaluationPoint::NewtonBase,value);double sum=0;for(int i=0;i<nT;++i)sum+=value.HostRead()[i];return runtime.sum(sum);};
        {AcceptedFieldScope publication(fields);p.solution()=15;mfem::Vector pending;p.solution().GetTrueDofs(pending);p.acceptTrueDofs(pending);require(p.acceptedTrueDofs().Min()==2,"Subsolve changed Accepted backing store");publication.publish();require(p.acceptedTrueDofs().Min()==15,"Acceptance did not publish actual state");evidence["accepted_after_publication"]=accepted_value();require(std::abs(evidence["accepted_after_publication"]-6.44)<2e-12,"Accepted evaluator missed publication");p.solution()=19;p.acceptTrueDofs(pending);require(p.acceptedTrueDofs().Min()==15,"Outer sweep changed Accepted backing store");}
        p.restoreAccepted(accepted_old);fields.get("T").restoreAccepted(accepted_T_old);evidence["accepted_after_restore"]=accepted_value();require(std::abs(evidence["accepted_after_restore"]-2)<2e-12,"Accepted evaluator reused data across restoration");rejects([&]{fields.get("T").restoreAccepted(accepted_old);},"different field");require(p.acceptedTrueDofs().Min()==2&&p.acceptedRollbackEpoch()>0,"Accepted restoration failed");
        std::shared_ptr<mfem::GridFunction> rebound;if(p.isParallel())rebound=std::make_shared<mfem::ParGridFunction>(&p.parSpace());else rebound=std::make_shared<mfem::GridFunction>(&p.space());*rebound=20;p.bindExternal(*rebound,rebound);
        rejects([&]{accepted_plan.snapshotExternal();},"Accepted source unavailable");rejects([&]{p.restoreAccepted(accepted_old);},"across external field generations");p.acceptCurrent();accepted_plan.snapshotExternal();require(p.acceptedTrueDofs().Min()==20,"Rebinding borrowed old accepted values");evidence["accepted_rebound_value"]=20;evidence["accepted_rebound_property"]=accepted_value();require(std::abs(evidence["accepted_rebound_property"]-5.6)<2e-12,"Accepted evaluator borrowed stale owner data");
        if(runtime.isRoot()){std::ostream* out=&std::cout;std::ofstream file;if(argc>2){file.open(argv[2]);out=&file;}*out<<std::setprecision(17)<<"{\n";bool first=true;for(const auto& e:evidence){if(!first)*out<<",\n";first=false;*out<<"  \""<<e.first<<"\": "<<e.second;}*out<<"\n}\n";std::cout<<"Material/state contract passed: "<<device<<", ranks="<<runtime.size()<<'\n';}
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
