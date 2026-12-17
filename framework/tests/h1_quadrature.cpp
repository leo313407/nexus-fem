#include "nexus/discretization/volume_quadrature.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool value, const char* message) { if (!value) throw std::runtime_error(message); }
void close(const mfem::Vector& a, const mfem::Vector& b) {
    mfem::Vector delta(a); delta -= b;
    require(delta.Norml2() <= 3e-12 * std::max(1.0, b.Norml2()), "Volume comparison failed");
}
template<class F> void rejects(F f) {
    bool caught = false; try { f(); } catch (const std::runtime_error&) { caught = true; }
    require(caught, "Invalid volume contract accepted");
}
struct Reaction {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x,Nexus::PointParameters,Nexus::PointOutput y)const{y[0]=x[0]*x[0];}
    MFEM_HOST_DEVICE void direction(Nexus::PointInput x,Nexus::PointInput dx,Nexus::PointParameters,Nexus::PointOutput y)const{y[0]=2*x[0]*dx[0];}
};
void planGeometry(Nexus::RuntimeContext& runtime) {
    Nexus::MeshRegistry meshes; Nexus::MeshConfig mesh;
    mesh.name="geometry";mesh.nx=mesh.ny=3;mesh.parallel=runtime.size()>1;meshes.create(mesh);
    Nexus::FieldRegistry fields; Nexus::FieldConfig f;
    f.name="u";f.mesh=mesh.name;f.family="H1";f.order=2;fields.create(f,meshes);
    Nexus::EquationDefinition definition;definition.fields={"u"};
    Nexus::LocalContribution reaction;reaction.name="reaction";reaction.test_field="u";
    reaction.reads={{"u",Nexus::EvaluationChannel::Value}};
    reaction.tests={{Nexus::EvaluationChannel::Value}};reaction.response=Nexus::localResponse(Reaction{});
    definition.local_contributions.push_back(reaction);
    reaction.name="reaction_copy";definition.local_contributions.push_back(reaction);
    Nexus::DiscretePlan plan(definition,fields,runtime,"partial");
    auto& space=fields.get("u").space();mfem::Vector x(space.GetTrueVSize()),dx(x.Size()),r,old,updated;
    x=.7;dx.Randomize(63);x.UseDevice(true);dx.UseDevice(true);
    plan.residual(x,Nexus::EvaluationPoint::NewtonBase,r);plan.analyticAction(dx,old);
    const auto diagnostics=plan.diagnostics();
    require(diagnostics.at("plan_calls_h1_data_build")==1 && diagnostics.at("quadrature_view_count")==1,
            "Execution plan did not share read/test geometry");
    require(diagnostics.at("h1_gradient_entries")==0 && diagnostics.at("compiled_input_channels")==1,
            "Value-only declaration allocated or interpolated unused gradient channels");
    require(diagnostics.at("plan_calls_direction_view_hits")>=2,"Compatible current directions were not shared");
    mfem::Vector trial(x);trial+=.4;
    plan.residual(trial,Nexus::EvaluationPoint::Trial,r);plan.analyticAction(dx,updated);close(updated,old);
    plan.refreshPreconditioner({});plan.analyticAction(dx,updated);close(updated,old);
    if(!runtime.usesDevice()&&runtime.size()==1) {
        Nexus::DiscretePlan full(definition,fields,runtime,"full");
        full.residual(x,Nexus::EvaluationPoint::NewtonBase,r);full.analyticAction(dx,updated);close(updated,old);
        full.assembledTangent().Mult(dx,updated);close(updated,old);
        full.analyticAction(dx,updated);close(updated,old);
        full.refreshPreconditioner({});full.analyticAction(dx,updated);close(updated,old);
    }
    const auto revision=plan.versions().structure;
    space.GetMesh()->Transform([](const mfem::Vector& a,mfem::Vector& b){b=a;b[0]*=1.2;});
    rejects([&]{plan.residual(x,Nexus::EvaluationPoint::NewtonBase,r);});
    plan.snapshotExternal();plan.residual(x,Nexus::EvaluationPoint::NewtonBase,r);plan.analyticAction(dx,updated);
    old*=1.2;close(updated,old);
    require(plan.versions().structure==revision+1,"Geometry did not recompile the execution plan");
}
void check(mfem::FiniteElementSpace& space, int order) {
    using C = Nexus::EvaluationChannel;
    const int dim = space.GetMesh()->SpaceDimension();
    const auto& rule = mfem::IntRules.Get(space.GetTypicalFE()->GetGeomType(), 3 * order + 2);
    std::vector<Nexus::TestChannel> channels{{C::Value, 0}};
    for (int d=0; d<dim; ++d) channels.push_back({C::Gradient,d});
    auto data = Nexus::VolumeQuadrature::sharedData(space, rule);
    require(bool(data), "Compact H1 was not selected");
    Nexus::VolumeQuadrature full(space, rule, channels, data);
    Nexus::VolumeQuadrature view(space, rule, {{C::Gradient,1},{C::Value,0},{C::Gradient,0},{C::Gradient,1}}, data);
    require(full.sharedData() == view.sharedData(), "Channel views duplicated data");
    require(data->shape().Size() == rule.GetNPoints()*space.GetTypicalFE()->GetDof(), "Reference shapes duplicated per element");
    auto values_only=Nexus::VolumeQuadrature::sharedData(space,rule,false);
    require(!values_only->hasGradients()&&values_only->gradient().Size()==0,"Value-only geometry stores gradients");
    Nexus::VolumeQuadrature value_view(space,rule,{{C::Value,0}},values_only);
    rejects([&]{Nexus::VolumeQuadrature missing(space,rule,{{C::Gradient,0}},values_only);});
    mfem::Vector x(space.GetTrueVSize()), q, y, reference;
    x.Randomize(47); x.UseDevice(true); full.interpolate(x,q); full.integrate(q,y);
    // Independent MFEM variational assembly with exactly the same quadrature.
    mfem::BilinearForm form(&space);
    auto* mass = new mfem::MassIntegrator; mass->SetIntRule(&rule); form.AddDomainIntegrator(mass);
    auto* diffusion = new mfem::DiffusionIntegrator; diffusion->SetIntRule(&rule); form.AddDomainIntegrator(diffusion);
    form.Assemble(); form.Finalize();
    const auto* p=space.GetProlongationMatrix();
    mfem::Vector local(space.GetVSize()), applied(space.GetVSize());
    if(p) p->Mult(x,local); else local=x;
    form.Mult(local,applied); reference.SetSize(space.GetTrueVSize());
    if(p) p->MultTranspose(applied,reference); else reference=applied;
    close(y,reference);
    mfem::Vector value_q,value_y,value_reference;
    value_view.interpolate(x,value_q);value_view.integrate(value_q,value_y);
    mfem::BilinearForm mass_form(&space);auto* value_mass=new mfem::MassIntegrator;
    value_mass->SetIntRule(&rule);mass_form.AddDomainIntegrator(value_mass);mass_form.Assemble();mass_form.Finalize();
    mass_form.Mult(local,applied);value_reference.SetSize(space.GetTrueVSize());
    if(p)p->MultTranspose(applied,value_reference);else value_reference=applied;
    close(value_y,value_reference);
    // Reordered/subset/repeated channels and weighted adjoint, on real geometry.
    mfem::Vector v, f, transpose; view.interpolate(x,v); f.SetSize(v.Size()); f.Randomize(81); f.UseDevice(true);
    view.integrate(f,transpose);
    double expected=0.; const auto* a=v.HostRead(); const auto* b=f.HostRead(); const auto* w=view.weights().HostRead();
    for(int c=0;c<view.channels();++c) for(int i=0;i<view.points();++i) expected+=a[c*view.points()+i]*b[c*view.points()+i]*w[i];
    // P^T sums shared true DOFs; compare global rather than rank-local products.
    double local_dot=x*transpose, lhs=0.,rhs=0.;
    MPI_Allreduce(&local_dot,&lhs,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(&expected,&rhs,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    require(std::abs(lhs-rhs)<=3e-12*std::max(1.,std::abs(rhs)), "Weighted transpose mismatch");
    setenv("NEXUS_DISABLE_COMPACT_H1","1",1);
    Nexus::VolumeQuadrature dense(space,rule,{{C::Gradient,1},{C::Value,0},{C::Gradient,0},{C::Gradient,1}});
    unsetenv("NEXUS_DISABLE_COMPACT_H1");
    mfem::Vector dense_v,dense_t; dense.interpolate(x,dense_v); dense.integrate(f,dense_t);
    close(v,dense_v);close(transpose,dense_t);close(view.basis(),dense.basis());
    rejects([&]{Nexus::VolumeQuadrature bad(space,rule,{{C::Value,1}},data);});
    rejects([&]{Nexus::VolumeQuadrature bad(space,rule,{{C::Gradient,dim}},data);});
    rejects([&]{Nexus::VolumeQuadrature bad(space,rule,{{C::Divergence,0}},data);});
    std::unique_ptr<mfem::FiniteElementSpace> other;
    if(auto* mesh=dynamic_cast<mfem::ParMesh*>(space.GetMesh()))
        other=std::make_unique<mfem::ParFiniteElementSpace>(mesh,space.FEColl());
    else other=std::make_unique<mfem::FiniteElementSpace>(space.GetMesh(),space.FEColl());
    rejects([&]{Nexus::VolumeQuadrature bad(*other,rule,channels,data);});
    // A channel-independent data handle still belongs to one geometry revision.
    space.GetMesh()->NodesUpdated();
    rejects([&]{Nexus::VolumeQuadrature stale(space,rule,channels,data);});
    auto rebuilt=Nexus::VolumeQuadrature::sharedData(space,rule);
    require(rebuilt->matches(space,rule), "New geometry revision did not rebuild data");
    std::cout << "H1 order=" << order << " dim=" << dim << " elements=" << space.GetNE() << " independent_matrix/adjoint/channels/shared_data=passed\n";
}
}
int main(int argc,char** argv) {
    try {
        Nexus::RuntimeContext runtime(argc,argv,argc>1?argv[1]:"cpu","round_robin_shared");
        int ranks=0;MPI_Comm_size(runtime.communicator(),&ranks);
        for(int kind=0;kind<4;++kind) for(int order=1;order<=3;++order) {
            auto mesh=kind==2 ? mfem::Mesh::MakeCartesian3D(2,2,2,mfem::Element::HEXAHEDRON,1.3,.7,.9)
                :mfem::Mesh::MakeCartesian2D(3,3,kind==1?mfem::Element::TRIANGLE:mfem::Element::QUADRILATERAL,true,1.3,.7);
            if(kind==3){mesh.EnsureNCMesh();mfem::Array<int> refine({0});mesh.GeneralRefinement(refine);}
            mesh.Transform([](const mfem::Vector& x,mfem::Vector& y){y=x;y[0]+=.13*x[0]*x[1];y[1]+=.08*x[0];});
            mfem::H1_FECollection fec(order,mesh.Dimension());
            if(ranks>1){mfem::ParMesh parallel(runtime.communicator(),mesh);mfem::ParFiniteElementSpace space(&parallel,&fec);check(space,order);}
            else {mfem::FiniteElementSpace space(&mesh,&fec);check(space,order);}
        }
        planGeometry(runtime);
        return 0;
    } catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
