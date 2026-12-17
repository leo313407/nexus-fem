#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/discretization/volume_quadrature.hpp"
#include "nexus/material/local_property_batch.hpp"
#include "nexus/time/transient_system.hpp"
#include "nexus/solver/pressure_solver_service.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

struct CubicReactionDiffusion {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x,Nexus::PointParameters,Nexus::PointOutput y)const {
        y[0]=x[0]*x[0]*x[0]-1.0;y[1]=x[1];y[2]=x[2];
    }
    MFEM_HOST_DEVICE void direction(Nexus::PointInput x,Nexus::PointInput dx,Nexus::PointParameters,Nexus::PointOutput y)const {
        y[0]=3*x[0]*x[0]*dx[0];y[1]=dx[1];y[2]=dx[2];
    }
};

struct PolynomialProperties {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x,Nexus::PointParameters,Nexus::PointOutput y)const{y[0]=x[0]*x[0];y[1]=x[0]*x[0]*x[0];}
    MFEM_HOST_DEVICE void direction(Nexus::PointInput x,Nexus::PointInput dx,Nexus::PointParameters,Nexus::PointOutput y)const{y[0]=2*x[0]*dx[0];y[1]=3*x[0]*x[0]*dx[0];}
};
class ProjectionOnlySource final:public mfem::Coefficient {
public:
    explicit ProjectionOnlySource(bool device):device_(device){}
    double Eval(mfem::ElementTransformation&,const mfem::IntegrationPoint&)override {
        if(device_)throw std::runtime_error("Device-native volume load unexpectedly invoked host point evaluation");return 2.0;
    }
    void Project(mfem::QuadratureFunction& q)override{q=2.0;}
private:bool device_;
};
int main(int argc,char** argv) {
    try {
        const std::string device=argc>1?argv[1]:"cpu";
        Nexus::RuntimeContext runtime(argc,argv,device,"round_robin_shared");
        Nexus::MeshRegistry meshes;Nexus::MeshConfig mesh;mesh.name="mesh";mesh.nx=3;mesh.ny=2;mesh.lx=2;mesh.parallel=runtime.size()>1;
        meshes.create(mesh);Nexus::FieldRegistry fields;
        for(const auto& family:{"H1","L2","RT"}) {Nexus::FieldConfig f;f.name=family;f.mesh="mesh";f.family=family;f.order=1;fields.create(f,meshes);}
        for(const auto& family:{"H1","L2","RT"}) {
            Nexus::FieldConfig f;f.name=std::string(family)+"_replicated";f.mesh="mesh";f.family=family;f.order=1;f.components=2;fields.create(f,meshes);
            Nexus::EquationDefinition invalid;invalid.fields={f.name};bool rejected=false;
            try{Nexus::DiscretePlan p(invalid,fields,runtime,"partial");}
            catch(const std::runtime_error& e){rejected=std::string(e.what()).find("requires components=1")!=std::string::npos;}
            if(!rejected)throw std::runtime_error("Unsupported replicated finite-element layout reached native assembly");
        }
        const auto& rule=mfem::IntRules.Get(mfem::Geometry::SQUARE,5);
        for(const auto& family:{"H1","L2","RT"}) {
            auto& field=fields.get(family);std::vector<Nexus::TestChannel> channels{{Nexus::EvaluationChannel::Value,0}};
            if(std::string(family)=="RT") {channels.push_back({Nexus::EvaluationChannel::Value,1});channels.push_back({Nexus::EvaluationChannel::Divergence,0});}
            else {channels.push_back({Nexus::EvaluationChannel::Gradient,0});channels.push_back({Nexus::EvaluationChannel::Gradient,1});}
            Nexus::VolumeQuadrature evaluation(field.space(),rule,channels);
            mfem::Vector x(field.space().GetTrueVSize()),q,paired,load;
            x.Randomize(92+runtime.rank());x.UseDevice(true);evaluation.interpolate(x,q);
            paired.SetSize(q.Size());paired.Randomize(17+runtime.rank());paired.UseDevice(true);
            evaluation.integrate(paired,load);
            const int n=evaluation.points();const auto* w=evaluation.weights().HostRead();
            const auto* a=q.HostRead();const auto* b=paired.HostRead();double expected=0;
            for(int c=0;c<evaluation.channels();++c)for(int i=0;i<n;++i)expected+=w[i]*a[c*n+i]*b[c*n+i];
            const double actual=runtime.sum(x*load),reference=runtime.sum(expected);
            if(std::abs(actual-reference)>1e-12*std::max(1.0,std::abs(reference)))throw std::runtime_error("Weighted adjoint failed for "+std::string(family));
        }
        auto& h1=fields.get("H1");h1.solution()=3;
        auto batch=std::make_shared<Nexus::LocalPropertyBatch>(Nexus::localResponse(PolynomialProperties{}),std::vector<const mfem::GridFunction*>{&h1.solution()},2);
        mfem::QuadratureSpace qs(*h1.space().GetMesh(),rule);mfem::QuadratureFunction q1(qs),q2(qs);
        auto square=batch->coefficient(0),cube=batch->coefficient(1);square->Project(q1);cube->Project(q2);
        if(batch->projections()!=1||std::abs(q1.Min()-9)>1e-12||std::abs(q2.Max()-27)>1e-12)throw std::runtime_error("Property batch outputs/reuse failed");
        h1.solution()=5;square->Project(q1);if(std::abs(q1.Max()-9)>1e-12)throw std::runtime_error("Frozen property state read a live trial");
        batch->capture();square->Project(q1);cube->Project(q2);
        auto* tr=h1.space().GetElementTransformation(0);const auto& ip=rule.IntPoint(0);
        if(batch->projections()!=2||std::abs(q1.Min()-25)>1e-12||std::abs(cube->Eval(*tr,ip)-125)>1e-12)throw std::runtime_error("Property snapshot refresh or point adapter failed");
        fields.get("H1").solution()=0.2;
        Nexus::EquationDefinition definition;definition.fields={"H1"};
        Nexus::LocalContribution reaction;reaction.name="cubic";reaction.test_field="H1";
        reaction.reads={{"H1",Nexus::EvaluationChannel::Value},{"H1",Nexus::EvaluationChannel::Gradient,0},{"H1",Nexus::EvaluationChannel::Gradient,1}};
        reaction.tests={{Nexus::EvaluationChannel::Value},{Nexus::EvaluationChannel::Gradient,0},{Nexus::EvaluationChannel::Gradient,1}};
        reaction.response=Nexus::localResponse(CubicReactionDiffusion{});definition.local_contributions.push_back(reaction);
        Nexus::SystemConfig config;config.name="external_physics";config.assembly="partial";config.solver.type="gmres";
        config.solver.relative_tolerance=1e-11;config.execution["check_tangent"]=true;
        auto system=Nexus::buildEquationSystem(config,definition,fields,runtime);
        if(!system->solve())throw std::runtime_error("Common compiler nonlinear solve did not converge");
        mfem::ConstantCoefficient one(1.0);const double error=fields.get("H1").solution().ComputeL2Error(one);
        if(error>1e-8 || system->diagnostics().at("tangent_direction_relative_error")>1e-7)
            throw std::runtime_error("Independent cubic solution or tangent failed");
        Nexus::DiscretePlan plan(definition,fields,runtime,"partial");plan.snapshotExternal();
        mfem::Vector base(h1.space().GetTrueVSize()),trial,direction(base.Size()),r,j1,j2;
        base=0.7;direction.Randomize(13);direction.UseDevice(true);plan.residual(base,Nexus::EvaluationPoint::NewtonBase,r);plan.analyticAction(direction,j1);
        const auto base_version=plan.versions().newton_base;trial=base;trial+=.2;plan.residual(trial,Nexus::EvaluationPoint::Trial,r);plan.analyticAction(direction,j2);j2-=j1;
        if(j2.Norml2()>1e-13||plan.versions().newton_base!=base_version||plan.versions().trial==0)throw std::runtime_error("Trial evaluation contaminated the Newton base");
        plan.accept(base);const auto accepted_version=plan.versions().accepted;plan.accept(trial,false);plan.restoreAcceptedVersion(accepted_version);
        if(plan.versions().accepted!=accepted_version||plan.versions().rollback_epoch!=1)throw std::runtime_error("Accepted state rollback version failed");
        const auto structure_version=plan.versions().structure;const auto old_cache=plan.cache();
        std::shared_ptr<mfem::GridFunction> rebound;if(h1.isParallel())rebound=std::make_shared<mfem::ParGridFunction>(&h1.parSpace());else rebound=std::make_shared<mfem::GridFunction>(&h1.space());*rebound=h1.solution();h1.bindExternal(*rebound,rebound);plan.snapshotExternal();
        if(plan.versions().structure!=structure_version+1||plan.cache()==old_cache)throw std::runtime_error("Compatible field rebinding did not recompile the plan");
        Nexus::FieldConfig extra;extra.name="H1b";extra.mesh="mesh";extra.family="H1";extra.order=1;fields.create(extra,meshes);
        // Current unowned native/local inputs must fail; Snapshot and Accepted
        // must consume distinct values while the live field changes.
        {
        fields.get("H1b").solution()=3.;Nexus::AcceptedFieldScope publication(fields);publication.publish();
        fields.get("H1b").solution()=7.;
        Nexus::EquationDefinition frozen;frozen.fields={"H1"};
        Nexus::Contribution input;input.name="external";input.test_field="H1";input.trial_field="H1b";
        frozen.contributions={input};bool current_rejected=false;
        try {Nexus::DiscretePlan forbidden(frozen,fields,runtime,"partial");}
        catch(const std::exception& e){current_rejected=std::string(e.what()).find("Current trial field")!=std::string::npos;}
        if(!current_rejected)throw std::runtime_error("Unowned Current native trial silently froze");
        mfem::Vector snapshots[2];
        for(int index=0;index<2;++index){
            frozen.contributions[0].trial_state=index?Nexus::StateLevel::Accepted:Nexus::StateLevel::Snapshot;
            Nexus::DiscretePlan read(frozen,fields,runtime,"partial");read.affineRhs(snapshots[index]);
            mfem::Vector dx(read.layout().algebraOffsets().Last()),dy;dx=1.;read.analyticAction(dx,dy);
            if(dy.Norml2()>1e-14)throw std::runtime_error("Frozen native input retained a current derivative");
        }
        snapshots[0]*=3./7.;snapshots[0]-=snapshots[1];
        if(snapshots[0].Norml2()>1e-12)throw std::runtime_error("Snapshot/Accepted native source conflated");
        }
        Nexus::EquationDefinition ordinary;ordinary.fields={"H1","H1b"};
        const double matrix[4]={.8,1.4,1.2,2.1};
        for(int i=0;i<2;++i)for(int j=0;j<2;++j){Nexus::Contribution c;c.name="matrix_"+std::to_string(i)+std::to_string(j);c.test_field=ordinary.fields[i];c.trial_field=ordinary.fields[j];c.kind=Nexus::NumericalTerm::Mass;c.attribute_values={matrix[2*i+j]};ordinary.contributions.push_back(c);}
        Nexus::EquationDefinition compact;compact.fields=ordinary.fields;Nexus::StructuredMassContribution structured;structured.name="rank_one";structured.fields=compact.fields;structured.attribute_region={0};structured.left={2,3};structured.right={.4,.7};compact.structured_contributions.push_back(structured);
        Nexus::DiscretePlan expanded(ordinary,fields,runtime,"partial"),rank_one(compact,fields,runtime,"partial");
        mfem::Vector probe(expanded.layout().algebraOffsets().Last()),expanded_value,compact_value;probe.Randomize(27);probe.UseDevice(true);
        expanded.analyticAction(probe,expanded_value);rank_one.analyticAction(probe,compact_value);compact_value-=expanded_value;
        if(compact_value.Norml2()>1e-12*std::max(1.,expanded_value.Norml2()))throw std::runtime_error("Structured and ordinary contribution representations disagree");
        // A second representation must agree with the mathematical derivative,
        // including structured terms mixed with native and nonlinear terms.
        if(!runtime.usesDevice()&&runtime.size()==1) {
            for(bool rank:{false,true}) {
                auto mixed=compact;mixed.fields={"H1b","H1"};
                mixed.contributions=ordinary.contributions;
                mixed.local_contributions=definition.local_contributions;
                auto& term=mixed.structured_contributions.front();term.scale=-.75;
                if(!rank){term.left.clear();term.right.clear();term.coupling={.8,1.4,1.2,2.1};}
                Nexus::DiscretePlan full(mixed,fields,runtime,"full");
                mfem::Vector x(probe.Size()),delta(probe.Size()),residual,jvp,assembled(probe.Size());
                x=.6;delta.Randomize(71);full.residual(x,Nexus::EvaluationPoint::NewtonBase,residual);
                full.analyticAction(delta,jvp);full.assembledTangent().Mult(delta,assembled);assembled-=jvp;
                if(assembled.Norml2()>2e-12*std::max(1.,jvp.Norml2()))throw std::runtime_error("Mixed structured assembled tangent differs from JVP");
            }
        }
        bool invalid_div_channel=false;
        try{Nexus::VolumeQuadrature invalid(fields.get("RT").space(),rule,{{Nexus::EvaluationChannel::Divergence,1}});}
        catch(const std::runtime_error&){invalid_div_channel=true;}
        if(!invalid_div_channel)throw std::runtime_error("Divergence has exactly one scalar component");
        config.execution["solve_mode"]=std::string("linear");
        bool rejected=false;try{auto invalid=Nexus::buildEquationSystem(config,definition,fields,runtime);}
        catch(const std::runtime_error& e){rejected=std::string(e.what()).find("cubic")!=std::string::npos;}
        if(!rejected)throw std::runtime_error("Nonlinear group must reject explicit linear mode");
        Nexus::EquationDefinition projected_load;projected_load.fields={"H1"};Nexus::Contribution load;load.name="device_volume_load";load.test_field="H1";load.kind=Nexus::NumericalTerm::Source;
        load.coefficient=std::make_shared<ProjectionOnlySource>(runtime.usesDevice());projected_load.contributions.push_back(load);
        Nexus::DiscretePlan load_plan(projected_load,fields,runtime,"partial");mfem::Vector projected_rhs;load_plan.affineRhs(projected_rhs);
        if(!(projected_rhs.Norml2()>0))throw std::runtime_error("Device-native volume load was not compiled");
        auto invalid_read=definition;invalid_read.local_contributions[0].reads[0].component=1;
        bool invalid_channel_rejected=false;try{Nexus::DiscretePlan invalid(invalid_read,fields,runtime,"partial");}
        catch(const std::runtime_error& e){invalid_channel_rejected=std::string(e.what()).find("read channel")!=std::string::npos;}
        if(!invalid_channel_rejected)throw std::runtime_error("Scalar VALUE component mismatch was silently reinterpreted");
        Nexus::EquationDefinition invalid_divergence;invalid_divergence.fields={"RT","L2"};Nexus::Contribution div;
        div.name="weighted_divergence";div.test_field="L2";div.trial_field="RT";div.kind=Nexus::NumericalTerm::Divergence;div.coefficient=std::make_shared<mfem::ConstantCoefficient>(2);
        invalid_divergence.contributions.push_back(div);bool invalid_weight_rejected=false;
        try{Nexus::DiscretePlan invalid(invalid_divergence,fields,runtime,"partial");}catch(const std::runtime_error& e){invalid_weight_rejected=std::string(e.what()).find("unit coefficient")!=std::string::npos;}
        if(!invalid_weight_rejected)throw std::runtime_error("Unsupported divergence coefficient was silently ignored");
        auto unit_divergence=invalid_divergence;unit_divergence.contributions[0].coefficient.reset();unit_divergence.contributions[0].attribute_values={1};unit_divergence.contributions[0].refresh_on_snapshot=true;
        Nexus::DiscretePlan unit_plan(unit_divergence,fields,runtime,"partial");unit_plan.snapshotExternal();
        // Controlled numerical ablation: final operator and final PC action,
        // not just convergence flags, must survive each private optimization.
        for(bool saddle:{false,true}) {
            const bool amg_control=saddle&&runtime.size()>1&&std::getenv("NEXUS_TEST_AMG_ABLATION");
            const std::string audit_prefix=std::getenv("NEXUS_SADDLE_AUDIT_PREFIX")?std::getenv("NEXUS_SADDLE_AUDIT_PREFIX"):"";
            Nexus::EquationDefinition d;d.fields=saddle?std::vector<std::string>{"RT","L2"}:std::vector<std::string>{"H1"};
            Nexus::Contribution mass;mass.name="mass";mass.diagnostic_group="mass";mass.test_field=mass.trial_field=d.fields.front();mass.kind=saddle?Nexus::NumericalTerm::VectorMass:Nexus::NumericalTerm::Mass;mass.attribute_values={1.3};d.contributions.push_back(mass);
            if(saddle) {
                auto divergence=unit_divergence.contributions.front();divergence.name="div";divergence.refresh_on_snapshot=false;d.contributions.push_back(divergence);
                divergence.name="transpose";divergence.transpose=true;d.contributions.push_back(divergence);
                d.saddle_blocks.push_back({"RT","L2"});
            }else {auto flux=mass;flux.name="flux";flux.diagnostic_group="flux";flux.kind=Nexus::NumericalTerm::Diffusion;flux.attribute_values={2.1};d.contributions.push_back(flux);}
            mfem::Vector reference_action,reference_pc,reference_mass,reference_flux;
            std::shared_ptr<Nexus::TransientStepData> delivered;
            for(int variant=0;variant<3;++variant) {
                const bool optimized=variant==2;
                if(amg_control&&!audit_prefix.empty())setenv("NEXUS_SADDLE_AUDIT_PREFIX",(audit_prefix+"-"+std::to_string(variant)).c_str(),1);
                for(const auto* flag:{"NEXUS_DISABLE_NATIVE_FUSION","NEXUS_DISABLE_PC_FORM_REUSE","NEXUS_DISABLE_SADDLE_PRUNING"}) {
                    if(optimized)unsetenv(flag);else setenv(flag,"1",1);
                }
                Nexus::DiscretePlan p(d,fields,runtime,"partial");Nexus::SolverConfig options;options.type="fgmres";
                options.preconditioner=saddle?(amg_control?"mass_schur_amg":"mass_schur"):"jacobi";p.setSolverOptions(options);
                mfem::Vector input(p.layout().algebraOffsets().Last()),action,preconditioned(input.Size());input.Randomize(314+runtime.rank());input.UseDevice(true);
                p.analyticAction(input,action);p.refreshPreconditioner({})->Mult(input,preconditioned);
                if(variant==0){reference_action=action;reference_pc=preconditioned;}
                else {
                    action-=reference_action;preconditioned-=reference_pc;
                    const double action_error=action.Norml2()/std::max(1.,reference_action.Norml2()),pc_error=preconditioned.Norml2()/std::max(1.,reference_pc.Norml2());
                    if(runtime.isRoot())std::cout<<"optimization_parity saddle="<<saddle<<" variant="<<variant<<" action="<<action_error<<" pc="<<pc_error<<'\n';
                    if(action_error>1e-11||(!amg_control&&pc_error>1e-11))throw std::runtime_error("Operator/PC optimization changed its numerical action");
                    if(optimized&&!saddle&&p.diagnostics().at("plan_calls_pc_native_form_reuse")!=1)throw std::runtime_error("Controlled native form reuse did not execute");
                }
                if(!saddle) {
                    auto data=p.stepData(input,input,.1);auto mass_action=data.residualAction("mass"),flux_action=data.residualAction("flux");
                    delivered=std::make_shared<Nexus::TransientStepData>(data);
                    if(variant==0){reference_mass=mass_action;reference_flux=flux_action;}
                    else {
                        mass_action-=reference_mass;flux_action-=reference_flux;
                        if(mass_action.Norml2()>1e-12*std::max(1.,reference_mass.Norml2())||flux_action.Norml2()>1e-12*std::max(1.,reference_flux.Norml2()))throw std::runtime_error("Fusion changed individual mass/diffusion diagnostics");
                    }
                    if(optimized&&p.diagnostics().at("plan_calls_native_diagnostic_builds")!=2)throw std::runtime_error("Diagnostic terms were not compiled on demand");
                    auto checkpoint=p.checkpointState();checkpoint->restore();
                    // A delivered observation owns its original operators even
                    // when a later transaction invalidates the execution plan.
                    auto retained=data.residualAction("mass");retained-=reference_mass;
                    if(retained.Norml2()>1e-12*std::max(1.,reference_mass.Norml2()))throw std::runtime_error("Rollback invalidated delivered diagnostic storage");
                    p.snapshotExternal();mfem::Vector residual;p.residual(input,Nexus::EvaluationPoint::NewtonBase,residual);
                }
                if(optimized) {
                    auto checkpoint=p.checkpointState();checkpoint->restore();
                    if(p.diagnostics().at("preconditioner_mass_inverse_schur")!=0)throw std::runtime_error("Rollback retained an invalid preconditioner");
                    bool rejected=false;mfem::Vector residual;
                    try{p.residual(input,Nexus::EvaluationPoint::NewtonBase,residual);}
                    catch(const std::runtime_error& e){rejected=std::string(e.what()).find("snapshotExternal")!=std::string::npos;}
                    if(!rejected)throw std::runtime_error("Restored native residual used invalidated forms");
                    p.snapshotExternal();p.residual(input,Nexus::EvaluationPoint::NewtonBase,residual);
                    p.analyticAction(input,action);action-=reference_action;
                    if(action.Norml2()>1e-11*std::max(1.,reference_action.Norml2()))throw std::runtime_error("Rollback/recompile changed native action");
                    p.refreshPreconditioner({})->Mult(input,preconditioned);preconditioned-=reference_pc;
                    if(!amg_control&&preconditioned.Norml2()>1e-11*std::max(1.,reference_pc.Norml2()))throw std::runtime_error("Rollback/recompile changed native PC");
                }
            }
            if(delivered) {
                auto retained=delivered->residualAction("mass");retained-=reference_mass;
                if(retained.Norml2()>1e-12*std::max(1.,reference_mass.Norml2()))throw std::runtime_error("Delivered diagnostic borrowed destroyed plan storage");
            }
        }
        // Regional execution forms must not replace the existing whole-domain
        // PC approximation. Exercise two actual attributes, not just metadata.
        {
            Nexus::MeshConfig regional=mesh;regional.name="regional";regional.nx=4;regional.ny=2;
            meshes.create(regional);auto& region_mesh=meshes.get("regional");
            for(int e=0;e<region_mesh.GetNE();++e)region_mesh.GetElement(e)->SetAttribute(e%2+1);
            region_mesh.SetAttributes();Nexus::FieldRegistry region_fields;
            Nexus::FieldConfig f;f.name="regional_temperature";f.mesh="regional";region_fields.create(f,meshes);
            Nexus::EquationDefinition d;d.fields={f.name};
            Nexus::Contribution mass;mass.name="regional_mass";mass.test_field=mass.trial_field=f.name;mass.kind=Nexus::NumericalTerm::Mass;mass.attributes={1};d.contributions.push_back(mass);
            auto flux=mass;flux.name="diffusion";flux.kind=Nexus::NumericalTerm::Diffusion;flux.attributes.clear();d.contributions.push_back(flux);
            std::vector<std::string> assemblies={"partial"};if(!runtime.usesDevice()&&runtime.size()==1)assemblies.push_back("full");
            for(const auto& assembly:assemblies) {
                mfem::Vector reference_action,reference_pc;
                for(int variant=0;variant<3;++variant) {
                    if(variant==0)setenv("NEXUS_DISABLE_NATIVE_FUSION","1",1);else unsetenv("NEXUS_DISABLE_NATIVE_FUSION");
                    if(variant<2)setenv("NEXUS_DISABLE_PC_FORM_REUSE","1",1);else unsetenv("NEXUS_DISABLE_PC_FORM_REUSE");
                    Nexus::DiscretePlan p(d,region_fields,runtime,assembly);Nexus::SolverConfig options;options.preconditioner="jacobi";p.setSolverOptions(options);
                    mfem::Vector input(p.layout().algebraOffsets().Last()),action,result(input.Size());input.Randomize(411+runtime.rank());input.UseDevice(true);
                    p.analyticAction(input,action);p.refreshPreconditioner({})->Mult(input,result);
                    if(variant==0){reference_action=action;reference_pc=result;}
                    else {
                        action-=reference_action;result-=reference_pc;
                        if(action.Norml2()>1e-11*std::max(1.,reference_action.Norml2())||result.Norml2()>1e-11*std::max(1.,reference_pc.Norml2()))throw std::runtime_error("Regional fusion changed the operator or existing PC recipe");
                        auto metrics=p.diagnostics();if(metrics["plan_calls_native_fused_groups"]!=1||metrics["plan_calls_pc_native_form_reuse"]!=0)throw std::runtime_error("Regional execution/PC reuse eligibility was not respected");
                    }
                }
            }
        }
        // Preconditioner layouts must survive the caller's offset storage.
        mfem::IdentityOperator primary(2);mfem::Vector mass_diag(2),schur_diag(1);mass_diag[0]=2;mass_diag[1]=4;schur_diag[0]=6;
        std::unique_ptr<Nexus::PressurePreconditioner> pressure_pc;
        {mfem::Array<int> offsets({0,2,3});Nexus::SolverConfig pc_config;pc_config.preconditioner="mass_schur";
         pressure_pc=Nexus::PressureSolverService::createDiagonal(pc_config,offsets,primary,mass_diag,schur_diag,false,{"independent_test","diagonal",false,false,false});offsets[1]=0;}
        mfem::Vector pc_input(3),pc_output(3);pc_input[0]=2;pc_input[1]=4;pc_input[2]=6;pressure_pc->op().Mult(pc_input,pc_output);pc_output-=1;
        if(pc_output.Norml2()>1e-13)throw std::runtime_error("Pressure preconditioner borrowed caller-owned offsets");
        // Two separately declared evolution laws use one platform BDF history.
        h1.solution()=1;fields.get("H1b").solution()=2;
        std::vector<Nexus::EquationDefinition> evolution(2);std::vector<Nexus::SystemConfig> equations(2);
        for(int f=0;f<2;++f){const auto name=f?std::string("H1b"):std::string("H1");evolution[f].fields={name};
            Nexus::Contribution storage;storage.name="storage";storage.test_field=storage.trial_field=name;storage.kind=Nexus::NumericalTerm::Mass;storage.time_derivative=true;storage.attribute_values={1};
            evolution[f].contributions.push_back(storage);storage.name="decay";storage.time_derivative=false;storage.scale=f+1;evolution[f].contributions.push_back(storage);
            equations[f].name=name;equations[f].assembly="partial";equations[f].execution["bdf_order"]=3.0;equations[f].solver.type="gmres";equations[f].solver.relative_tolerance=1e-12;
        }
        Nexus::SolveConfig::Group group;group.name="two_evolution_laws";group.solve_mode=std::string("linear");
        auto evolution_system=Nexus::buildEquationGroup(group,{&equations[0],&equations[1]},evolution,fields,runtime,true);
        auto* transient=dynamic_cast<Nexus::TransientSystem*>(evolution_system.get());if(!transient)throw std::runtime_error("Transient group lost the common time interface");
        Nexus::TimeState time;time.dt=.1;transient->setupTime(time);transient->beginStep(time);transient->prepareStep(time);
        if(!transient->advanceStep(time))throw std::runtime_error("Transient group failed its first step");transient->acceptStep(time);transient->commitStep(time);
        const double a_error=std::abs(h1.solution().Min()-1/1.1),b_error=std::abs(fields.get("H1b").solution().Min()-2/1.2);
        if(a_error>1e-10||b_error>1e-10)throw std::runtime_error("Grouped BDF startup did not advance both fields");
        mfem::Vector accepted_a(h1.solution()),accepted_b(fields.get("H1b").solution());time.time=.1;transient->beginStep(time);transient->prepareStep(time);
        if(!transient->advanceStep(time))throw std::runtime_error("Transient group failed its trial step");transient->rejectStep(time);
        mfem::Vector difference(h1.solution());difference-=accepted_a;mfem::Vector other(fields.get("H1b").solution());other-=accepted_b;
        if(difference.Norml2()>1e-13||other.Norml2()>1e-13)throw std::runtime_error("Transient group rejection failed to restore every field");
        if(runtime.isRoot())std::cout<<"Common equation compiler: scalar nonlinear physics and H1/L2/RT adjoints passed\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
