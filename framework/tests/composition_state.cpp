#include "nexus/field/field_registry.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/equation/equation_lifecycle.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/coefficient/coefficient_registry.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/coupling/transfer_operator.hpp"
#include "nexus/material/local_property_batch.hpp"
#include "nexus/coefficient/expression_scalar_coefficient.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/discretization/stabilization.hpp"
#include "nexus/diagnostics/standard_observations.hpp"
#include <cmath>
#include <limits>
#include <iostream>
#include <stdexcept>
namespace {
struct Square {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x,Nexus::PointParameters,Nexus::PointOutput y)const{y[0]=x[0]*x[0];}
    MFEM_HOST_DEVICE void direction(Nexus::PointInput x,Nexus::PointInput dx,Nexus::PointParameters,Nexus::PointOutput y)const{y[0]=2*x[0]*dx[0];}
};
struct AlternateConstant final:mfem::ConstantCoefficient {
    explicit AlternateConstant(double value):mfem::ConstantCoefficient(1.),actual(value){}
    double Eval(mfem::ElementTransformation&,const mfem::IntegrationPoint&)override{return actual;}
    void Project(mfem::QuadratureFunction& values)override{values=actual;}
    double actual;
};
void check(double actual,double expected){if(!std::isfinite(actual)||std::abs(actual-expected)>1e-12)throw std::runtime_error("Stored input value differs from its declared source");}
}
int main(int argc,char** argv){try{
    const std::string device=argc>1?argv[1]:"cpu";Nexus::RuntimeContext runtime(argc,argv,device,"round_robin_shared",{});
    Nexus::CompositeEquationLifecycle unqualified(runtime);unqualified.add("opaque",std::make_shared<Nexus::EquationLifecycle>(),{"u"});if(unqualified.memberScoped())throw std::runtime_error("Composite wrapper bypassed lifecycle qualification");
    Nexus::MaterialStateConfig first;first.value=1.;first.unit="K";auto second=first;second.value=std::nextafter(1.,2.);if(Nexus::bindingIdentity({{"input",first}})==Nexus::bindingIdentity({{"input",second}}))throw std::runtime_error("Material identity lost value precision");second=first;second.unit="Pa";if(Nexus::bindingIdentity({{"input",first}})==Nexus::bindingIdentity({{"input",second}}))throw std::runtime_error("Material identity omitted input contract");
    {
        Nexus::MaterialStateConfig binding;binding.field="u";
        for(const auto& level:{"current","snapshot","accepted"}){binding.time_level=level;Nexus::validateDirectBinding(binding);}
        for(int failure=0;failure<5;++failure) {
            auto bad=binding;
            if(failure==0)bad.time_level="history";
            if(failure==1)bad.refresh="setup";
            if(failure==2)bad.component=7;
            if(failure==3)bad.source="different";
            if(failure==4)bad.value=3.;
            bool rejected=false;try{Nexus::validateDirectBinding(bad);}catch(const std::runtime_error&){rejected=true;}
            if(!rejected)throw std::runtime_error("Unsupported direct binding accepted");
        }
    }
    {
        Nexus::MeshRegistry meshes;Nexus::MeshConfig config;config.name="regions";config.nx=config.ny=2;config.parallel=true;meshes.create(config);
        auto& mesh=meshes.get("regions");mfem::Vector center;
        for(int e=0;e<mesh.GetNE();++e){auto* tr=mesh.GetElementTransformation(e);tr->Transform(mfem::Geometries.GetCenter(tr->GetGeometryType()),center);mesh.GetElement(e)->SetAttribute(center[0]<.5?1:2);}
        mesh.SetAttributes();Nexus::FieldRegistry fields;Nexus::FieldConfig f;f.name="u";f.mesh="regions";f.initial_value=2.;fields.create(f,meshes);
        Nexus::EquationDefinition d;d.fields={"u"};Nexus::LocalContribution c;c.test_field="u";c.tests={{Nexus::EvaluationChannel::Value,0}};c.reads={{"u",Nexus::EvaluationChannel::Value,0,Nexus::StateLevel::Current}};c.response=Nexus::localResponse(Square{});
        c.name="left";c.attributes={1};d.local_contributions.push_back(c);c.name="right";c.attributes={2};d.local_contributions.push_back(c);
        Nexus::DiscretePlan plan(d,fields,runtime,"partial");mfem::Vector base,result,direction;plan.gather(base);if(!plan.residual(base,Nexus::EvaluationPoint::NewtonBase,result))throw std::runtime_error("Region combination rejected valid base");check(runtime.sum(result.Sum()),4.);
        direction.SetSize(base.Size());direction.UseDevice(true);direction=1.;plan.analyticAction(direction,result);check(runtime.sum(result.Sum()),4.);
        if(plan.diagnostics().at("local_combined_groups")!=1.)throw std::runtime_error("Compatible regional responses were not combined");
        Nexus::EquationDefinition loads;loads.fields={"u"};for(int i=0;i<2;++i){Nexus::Contribution load;load.name="load"+std::to_string(i);load.test_field="u";load.kind=Nexus::NumericalTerm::Source;load.coefficient=std::make_shared<AlternateConstant>(2.+i);loads.contributions.push_back(load);}
        if(!runtime.usesDevice()){Nexus::DiscretePlan polymorphic(loads,fields,runtime,"full");if(!polymorphic.residual(base,Nexus::EvaluationPoint::NewtonBase,result))throw std::runtime_error("Polymorphic coefficient residual failed");check(runtime.sum(result.Sum()),-5.);}
        // A ConstantCoefficient subclass can override its mathematical value.
        // The weighted integral must consume Eval/Project, not the base member.
        AlternateConstant capacity(3.);
        auto energy = Nexus::scalarIntegralObservation(fields.get("u"), &capacity);
        const double weighted = energy.evaluate(0., fields, nullptr).at("");
        if (std::abs(weighted - 6.) > 1e-12)
            throw std::runtime_error("Polymorphic weighted integral: expected 6, got " + std::to_string(weighted));
        // Restricted scalar probes/compiled integral weights must reject an
        // overridden coefficient, rather than inspect the misleading base data.
        struct AlternateScalar final : Nexus::ScalarCoefficient {
            AlternateConstant value{3.};
            Nexus::CoefficientExecutionKind executionKind() const noexcept override {
                return Nexus::CoefficientExecutionKind::Native;
            }
            mfem::Coefficient& coefficient() override { return value; }
        };
        Nexus::ComponentRegistry registry;
        registry.registerCoefficient("overridden", [](const auto&, auto&, auto&, auto&, const auto&) {
            return std::make_unique<AlternateScalar>();
        });
        Nexus::CoefficientConfig source_config;source_config.name="overridden";source_config.type="overridden";
        Nexus::CoefficientRegistry coefficient_registry({source_config});Nexus::CouplingGraph graph;
        for (const auto* type : {"coefficient_value", "integral"}) {
            Nexus::SystemConfig config;config.name="coefficient-contract";config.equation.fields={"u"};
            Nexus::KernelConfig observation;observation.name="probe";observation.type=type;
            observation.test_field="u";observation.coefficient_name="overridden";
            config.equation.observables={observation};
            bool rejected=false;
            try { Nexus::composeEquation(config,fields,runtime,registry,graph,coefficient_registry); }
            catch (const std::runtime_error& e) {
                rejected=std::string(e.what()).find("requires")!=std::string::npos;
            }
            if (!rejected)throw std::runtime_error("Restricted observation accepted overridden static coefficient");
        }
        Nexus::SystemConfig probe_config;probe_config.name="regional-probe";probe_config.equation.fields={"u"};
        Nexus::KernelConfig probe;probe.name="regional";probe.type="coefficient_value";probe.test_field="u";
        probe.parameters["regional_time"]=std::string("1+t;2-t");
        probe_config.equation.observables={probe};
        auto regional = Nexus::composeEquation(probe_config,fields,runtime,registry,graph,coefficient_registry);
        regional.prepare_coefficients(2.);check(regional.diagnostics(fields).at("regional"),3.);
        regional.prepare_coefficients(4.);check(regional.diagnostics(fields).at("regional"),5.);
        mfem::QuadratureSpace first(&mesh,4),second(&mesh,4);mfem::QuadratureFunction a(first),b(second);
        Nexus::ExpressionScalarCoefficient expression("1+x",{},2);expression.coefficient().Project(a);expression.coefficient().Project(b);
        if(b.GetSpace()!=&second)throw std::runtime_error("Expression cache replaced its consumer quadrature-space owner");
        Nexus::CoupledExpressionScalarCoefficient coupled("2*u",{},2,{"u"},{&fields.get("u").solution()});coupled.coefficient().Project(a);coupled.coefficient().Project(b);
        if(b.GetSpace()!=&second)throw std::runtime_error("Coupled-expression cache replaced its consumer quadrature-space owner");
        check(b.Min(),4.);check(b.Max(),4.);
        Nexus::ExpressionScalarCoefficient clock_expression("1+t",{},2);clock_expression.coefficient().Project(a);check(a.Min(),1.);clock_expression.coefficient().SetTime(2.);clock_expression.coefficient().Project(b);check(b.Min(),3.);
        Nexus::CoupledExpressionScalarCoefficient coupled_clock("2*u+t",{},2,{"u"},{&fields.get("u").solution()});coupled_clock.coefficient().SetTime(3.);coupled_clock.coefficient().Project(a);check(a.Min(),7.);
        mfem::Vector zero(2);zero=0.;mfem::VectorConstantCoefficient velocity(zero);Nexus::StreamlineTestVelocity streamline(velocity,mesh,1.,1.);
        Nexus::HostScalarVectorProductCoefficient product(coupled.coefficient(),streamline);mfem::QuadratureFunction projected(first,2);projected.UseDevice(true);projected=std::numeric_limits<double>::quiet_NaN();product.Project(projected);
        const auto* projected_values=projected.HostRead();for(int i=0;i<projected.Size();++i)check(projected_values[i],0.);
        Nexus::HostOuterProductCoefficient tensor(streamline,velocity);mfem::QuadratureFunction projected_tensor(first,4);projected_tensor.UseDevice(true);projected_tensor=std::numeric_limits<double>::quiet_NaN();tensor.Project(projected_tensor);
        const auto* tensor_values=projected_tensor.HostRead();for(int i=0;i<projected_tensor.Size();++i)check(tensor_values[i],0.);
        Nexus::FieldConfig target_config;target_config.name="target";target_config.mesh="regions";target_config.order=2;fields.create(target_config,meshes);auto& target=fields.get("target");
        mfem::ParGridFunction source(&fields.get("u").parSpace());mfem::Vector accepted_zero(fields.get("u").space().GetTrueVSize());accepted_zero.UseDevice(true);accepted_zero=0.;source.SetFromTrueDofs(accepted_zero);
        auto* target_host=target.solution().HostWrite();std::fill(target_host,target_host+target.solution().Size(),std::numeric_limits<double>::quiet_NaN());
        Nexus::SameTopologyTransfer transfer;transfer.setup(*source.ParFESpace(),target.space());transfer.apply(source,target.solution());
        target_host=target.solution().HostReadWrite();for(int i=0;i<target.solution().Size();++i)check(target_host[i],0.);
    }
    {
        bool alive=false;int prepares=0;
        struct Owner {bool& alive;mfem::ConstantCoefficient value{1.};explicit Owner(bool& a):alive(a){alive=true;}~Owner(){alive=false;}};
        Nexus::ComponentRegistry components;auto item=[&](bool late){return [&,late](const Nexus::KernelConfig&,const Nexus::ContributionContext& c){Nexus::EquationPiece p;auto owner=c.sharedOwner<Owner>("shared-test-owner",[&]{return std::make_shared<Owner>(alive);});p.owner=owner;Nexus::Contribution term;term.test_field=term.trial_field="u";term.coefficient=std::shared_ptr<mfem::Coefficient>(&owner->value,[](auto*){});p.contributions.push_back(term);if(late)p.prepare=[owner,&prepares](double){++prepares;owner->value.constant=3.;};return p;};};
        components.registerContribution("early",item(false));components.registerContribution("late",item(true));Nexus::MeshRegistry meshes;Nexus::MeshConfig mesh;mesh.name="mesh";mesh.nx=mesh.ny=2;mesh.parallel=true;meshes.create(mesh);Nexus::FieldRegistry fields;Nexus::FieldConfig f;f.name="u";f.mesh="mesh";fields.create(f,meshes);Nexus::CouplingGraph coupling;Nexus::CoefficientRegistry coefficients;Nexus::SystemConfig config;config.name="owner-test";config.equation.fields={"u"};Nexus::KernelConfig first;first.name="first";first.type="early";auto second=first;second.name="second";second.type="late";config.equation.kernels={first,second};
        {auto definition=Nexus::composeEquation(config,fields,runtime,components,coupling,coefficients);if(!alive)throw std::runtime_error("Composer dropped a coefficient owner without hooks");definition.prepare_coefficients(0.);if(prepares!=1)throw std::runtime_error("Shared late owner hook was dropped or duplicated");check(dynamic_cast<mfem::ConstantCoefficient&>(*definition.contributions.front().coefficient).constant,3.);}
        if(alive)throw std::runtime_error("Composer retained an owner after its definition expired");
    }
    auto serial=mfem::Mesh::MakeCartesian2D(2,2,mfem::Element::QUADRILATERAL);mfem::ParMesh mesh(MPI_COMM_WORLD,serial);
    Nexus::FieldConfig config;config.name="u";config.initial_value=1.;Nexus::Field field(config,mesh);
    field.solution()=2.;Nexus::FieldStateView accepted(field,Nexus::StateLevel::Accepted),frozen(field,Nexus::StateLevel::Snapshot);
    check(accepted.values().Min(),1.);check(frozen.values().Min(),2.);field.solution()=3.;accepted.capture();check(accepted.values().Max(),1.);check(frozen.values().Max(),2.);frozen.capture();check(frozen.values().Min(),3.);
    auto point=frozen.checkpointState();field.solution()=4.;frozen.capture();point->restore();check(frozen.values().Max(),3.);
    field.acceptCurrent();accepted.capture();check(accepted.values().Min(),4.);
    auto batch=std::make_shared<Nexus::LocalPropertyBatch>(Nexus::localResponse(Square{}),std::vector<const mfem::GridFunction*>{&frozen.values()},1);
    auto& tr=*mesh.GetElementTransformation(0);const auto& ip=mfem::Geometries.GetCenter(tr.GetGeometryType());check(batch->evaluate(0,tr,ip),9.);
    auto saved=batch->checkpointState();mfem::ParGridFunction replacement(&field.parSpace());replacement=5.;batch->rebind({&replacement});batch->capture();check(batch->evaluate(0,tr,ip),25.);const auto changed=batch->revision();saved->restore();check(batch->evaluate(0,tr,ip),9.);if(batch->revision()<=changed)throw std::runtime_error("Restoration reused a stale property cache revision");
    mfem::QuadratureSpace space(&mesh,4);mfem::QuadratureFunction values(space);batch->project(0,values);const auto* data=values.HostRead();for(int i=0;i<values.Size();++i)check(data[i],9.);
    Nexus::RegionalTimeCoefficient clock("1+t;2-t");clock.setTime(.25);auto old=clock.checkpointState();clock.setTime(.75);old->restore();check(clock.coefficient().GetTime(),.25);
    if(runtime.isRoot())std::cout<<"composition stored-input and property restoration passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
