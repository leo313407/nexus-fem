#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/material/scalar_material_response.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/coefficient/coefficient_registry.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/system/linear_system.hpp"
#include <cmath>
#include <iostream>

using namespace Nexus;
namespace {
void require(bool value,const char* message) { if(!value) throw std::runtime_error(message); }
struct Conductivity {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const { y[0]=1+.1*x[0]; }
    MFEM_HOST_DEVICE void direction(PointInput,PointInput dx,PointParameters,PointOutput y)const { y[0]=.1*dx[0]; }
};
struct Flux {
    // q=(0,T^2 p_z+k(T) T_z), an open transport flux unrelated to reactor physics.
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const {
        y[0]=0; y[1]=x[0]*x[0]*x[1]+x[3]*x[2];
    }
    MFEM_HOST_DEVICE void direction(PointInput x,PointInput dx,PointParameters,PointOutput y)const {
        y[0]=0; y[1]=2*x[0]*dx[0]*x[1]+x[0]*x[0]*dx[1]+dx[3]*x[2]+x[3]*dx[2];
    }
};
struct Square {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const { y[0]=x[0]*x[0]; }
    MFEM_HOST_DEVICE void direction(PointInput x,PointInput dx,PointParameters,PointOutput y)const { y[0]=2*x[0]*dx[0]; }
};
struct AffineFlux {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const{y[0]=0.;y[1]=1.+2.*x[0];}
    MFEM_HOST_DEVICE void direction(PointInput,PointInput dx,PointParameters,PointOutput y)const{y[0]=0.;y[1]=2.*dx[0];}
};
struct InvalidFlux {
    MFEM_HOST_DEVICE void value(PointInput,PointParameters,PointOutput y)const{y[0]=0.;y[1]=NAN;}
    MFEM_HOST_DEVICE void direction(PointInput,PointInput,PointParameters,PointOutput y)const{y[0]=y[1]=0.;}
};
double norm(const mfem::Vector& x,const RuntimeContext& r) { return std::sqrt(r.sum(x*x)); }
}
int main(int argc,char** argv) {
    try {
        RuntimeContext runtime(argc,argv,argc>1?argv[1]:"cpu","round_robin_shared");
        MeshRegistry meshes; MeshConfig mesh;mesh.name="mesh";mesh.nx=4;mesh.ny=3;mesh.parallel=runtime.size()>1;
        meshes.create(mesh,runtime.communicator()); FieldRegistry fields;
        for(const auto& name:{"T","p"}) { FieldConfig f;f.name=name;f.mesh="mesh";f.order=2;f.quantity=name;f.unit="1";f.initial_value=1;fields.create(f,meshes); }
        { FieldConfig f;f.name="average";f.mesh="mesh";f.family="L2";f.order=0;f.quantity="square";f.unit="1";fields.create(f,meshes); }
        auto material=std::make_shared<ScalarMaterialResponse>(std::vector<QuantityContract>{{"T","T","1","test"}},
            QuantityContract{"k","test_conductivity","1","test"},ScalarMaterialResponse::Data{localResponse(Conductivity{}),"boundary-test@1"},DerivativeCapability::Analytic);
        std::map<std::string,MaterialStateConfig> binding;binding["T"].field="T";binding["T"].unit="1";binding["T"].time_level="current";
        LocalContribution term;term.name="exterior";term.test_field="T";term.boundary=true;
        term.tests={{EvaluationChannel::NormalValue,0},{EvaluationChannel::NormalValue,1}};
        term.reads={{"T"},{"p",EvaluationChannel::Gradient,1},{"T",EvaluationChannel::Gradient,1}};
        term.materials={bindScalarMaterial("k",material,binding,fields)};term.response=localResponse(Flux{});
        EquationDefinition definition;definition.fields={"T","p"};definition.local_contributions={term};
        const auto assembly=runtime.usesDevice()||runtime.size()>1?"partial":"full";
        DiscretePlan plan(definition,fields,runtime,assembly);
        mfem::FunctionCoefficient t([](const mfem::Vector& x){return 2+x[0]+.5*x[1];});
        mfem::FunctionCoefficient p([](const mfem::Vector& x){return 3+x[0]*x[1]+.2*x[1]*x[1];});
        fields.get("T").solution().ProjectCoefficient(t);fields.get("p").solution().ProjectCoefficient(p);
        mfem::Vector base,r;plan.gather(base);plan.snapshotExternal();require(plan.residual(base,EvaluationPoint::NewtonBase,r),"Invalid boundary base");
        // Integral_0^1 [(2.5+x)^2(x+.4)-(2+x)^2*x+.025] dx = 307/60.
        require(std::abs(runtime.sum(r.Sum())-307./60.)<1e-11,"Boundary normal/trace integral is not conservative");
        for(int mode=0;mode<3;++mode) {
            mfem::Vector dx(base.Size());auto* a=dx.HostWrite();const int split=plan.layout().algebraOffsets()[1];
            for(int i=0;i<dx.Size();++i)a[i]=((mode==0&&i>=split)||(mode==1&&i<split))?0:std::sin(.41*(i+1+runtime.rank()));
            dx.UseDevice(true);mfem::Vector j;plan.residual(base,EvaluationPoint::NewtonBase,r);plan.analyticAction(dx,j);
            require(norm(j,runtime)>1e-4,"Missing boundary direction");double best=1;
            for(double eps:{1e-3,1e-4,1e-5,1e-6,1e-7}) {
                mfem::Vector plus(base),minus(base),rp,rm;plus.Add(eps,dx);minus.Add(-eps,dx);
                require(plan.residual(plus,EvaluationPoint::Trial,rp)&&plan.residual(minus,EvaluationPoint::Trial,rm),"Invalid boundary trial");
                rp-=rm;rp/=2*eps;rp-=j;best=std::min(best,norm(rp,runtime)/norm(j,runtime));
            }
            require(best<1e-8,"Boundary material/value/gradient chain direction failed");
            if(!runtime.usesDevice()&&runtime.size()==1) { mfem::Vector exact;plan.assembledTangent().Mult(dx,exact);exact-=j;require(norm(exact,runtime)/norm(j,runtime)<2e-12,"Boundary matrix/JVP mismatch"); }
            if(runtime.isRoot())std::cout<<"direction "<<mode<<" best_relative_error "<<best<<'\n';
        }
        // Boundary attributes select faces, not the adjacent material attribute.
        definition.local_contributions.front().attributes={3};DiscretePlan top(definition,fields,runtime,assembly);
        require(top.residual(base,EvaluationPoint::NewtonBase,r),"Invalid restricted boundary");
        require(std::abs(runtime.sum(r.Sum())-9.325)<1e-11,"Boundary region selection failed");
        // Complete-residual stabilization preserves the constant-test balance,
        // and differentiates both the value source and nonlinear volume flux.
        for(const auto& rule:{std::string("gauss"),std::string("nodal")}) {
            auto volume=term;volume.boundary=false;volume.integration_rule=rule;
            volume.tests={{EvaluationChannel::Gradient,0},{EvaluationChannel::Gradient,1}};
            LocalContribution reaction;reaction.name="reaction";reaction.test_field="T";
            reaction.integration_rule=rule;reaction.reads={{"T"}};reaction.tests={{EvaluationChannel::Value}};reaction.response=localResponse(Square{});
            EquationDefinition unstabilized;unstabilized.fields={"T","p"};unstabilized.local_contributions={volume,reaction};
            DiscretePlan standard(unstabilized,fields,runtime,assembly);
            unstabilized.stabilizations.push_back({"T",{0.,1.},.5});
            DiscretePlan stabilized(unstabilized,fields,runtime,assembly);
            mfem::Vector plain,added,dx(base.Size()),j;
            require(standard.residual(base,EvaluationPoint::NewtonBase,plain)&&stabilized.residual(base,EvaluationPoint::NewtonBase,added),"Invalid stabilized base");
            added-=plain;require(std::abs(runtime.sum(added.Sum()))<1e-11,"Streamline term changed global balance");
            require(norm(added,runtime)>1e-4,"Missing stabilization");
            auto* data=dx.HostWrite();for(int i=0;i<dx.Size();++i)data[i]=std::sin(.37*(i+runtime.rank()+1));dx.UseDevice(true);
            stabilized.analyticAction(dx,j);double best=1.;
            for(double h:{1e-3,1e-4,1e-5,1e-6}) {
                mfem::Vector plus(base),minus(base),rp,rm;plus.Add(h,dx);minus.Add(-h,dx);
                require(stabilized.residual(plus,EvaluationPoint::Trial,rp)&&stabilized.residual(minus,EvaluationPoint::Trial,rm),"Invalid stabilized trial");
                rp-=rm;rp/=2*h;rp-=j;best=std::min(best,norm(rp,runtime)/norm(j,runtime));
            }
            require(best<1e-8,"Streamline residual/JVP mismatch");
            if(!runtime.usesDevice()&&runtime.size()==1) {
                mfem::Vector exact;stabilized.assembledTangent().Mult(dx,exact);exact-=j;
                require(norm(exact,runtime)/norm(j,runtime)<2e-12,"Streamline matrix/JVP mismatch");
            }
            if(runtime.isRoot())std::cout<<"streamline "<<rule<<" best_relative_error "<<best<<'\n';
            volume.materials.clear();volume.reads={{"T"}};volume.response=localResponse(AffineFlux{});volume.affine=true;
            unstabilized.local_contributions={volume};
            DiscretePlan affine(unstabilized,fields,runtime,assembly);mfem::Vector rhs,actual,expected;
            affine.affineRhs(rhs);affine.affineOperator().Mult(base,actual);actual-=rhs;
            require(affine.residual(base,EvaluationPoint::Trial,expected),"Invalid affine streamline residual");actual-=expected;
            require(norm(actual,runtime)<1e-11,"Stabilization lost an affine/frozen source on the RHS");
        }
        auto integral=term;integral.integral=true;integral.attributes={3};
        definition.accepted_metrics["top_flux"]=integral;
        LocalContribution square;square.name="square";square.test_field=square.output_field="average";
        square.integral=true;square.reads={{"T"}};square.tests={{EvaluationChannel::Value}};square.response=localResponse(Square{});
        definition.accepted_metrics["square"]=square;
        DiscretePlan observed(definition,fields,runtime,assembly);observed.snapshotExternal();observed.accept(base);
        require(std::abs(observed.acceptedMetrics().at("top_flux")-9.325)<1e-11,"Boundary functional failed");
        require(std::abs(observed.acceptedMetrics().at("square")-23./3.)<1e-11,"Nonlinear volume functional failed");
        mfem::FunctionCoefficient cell_average([](const mfem::Vector& x){const double t=2+x[0]+.5*x[1];return t*t+1./192.+1./432.;});
        mfem::GridFunction expected(&fields.get("average").space());expected.ProjectCoefficient(cell_average);
        mfem::Vector diff(fields.get("average").solution());diff-=expected;
        require(norm(diff,runtime)<1e-11,"Nonlinear cell-average projection failed");
        auto point=observed.checkpointState();fields.get("average").solution()=0.;point->restore();
        diff=fields.get("average").solution();diff-=expected;
        require(norm(diff,runtime)<1e-11,"Derived output rollback failed");
        // An invalid integral must retain the offending physical point, even
        // when final output is the first observer that reports the rejection.
        auto invalid_definition=definition;
        invalid_definition.accepted_metrics.clear();
        auto invalid_integral=integral;invalid_integral.response=localResponse(InvalidFlux{});invalid_integral.materials.clear();
        invalid_definition.accepted_metrics["invalid_flux"]=invalid_integral;
        DiscretePlan invalid_observer(invalid_definition,fields,runtime,assembly);
        invalid_observer.snapshotExternal();bool rejected=false,located=false;
        try{invalid_observer.accept(base);}catch(const std::runtime_error& e){
            const std::string error=e.what();rejected=error.find("Nonfinite response observation: invalid_flux")!=std::string::npos;
            located=error.find("position=(")!=std::string::npos&&error.find("element=")!=std::string::npos;
        }
        require(runtime.allTrue(rejected)&&runtime.max(located?1.:0.)==1.,"Invalid functional lost its integration-point location");
        EquationDefinition balance;balance.fields={"T"};
        Contribution diffusion;diffusion.name="diffusion";diffusion.test_field=diffusion.trial_field="T";diffusion.kind=NumericalTerm::Diffusion;
        Contribution source;source.name="source";source.test_field="T";source.kind=NumericalTerm::Source;
        balance.contributions={diffusion,source};balance.essential.push_back({"T",{2,4},0.});
        balance.residual_balances["balance"]={"T",1.};
        mfem::FunctionCoefficient exact([](const mfem::Vector& x){return .5*x[0]*(1-x[0]);});
        fields.get("T").solution().ProjectCoefficient(exact);
        DiscretePlan balanced(balance,fields,runtime,assembly);balanced.gather(base);balanced.accept(base);
        require(std::abs(balanced.acceptedMetrics().at("balance.dirichlet_reaction")+1.)<1e-11,"Essential reaction balance failed");
        require(balanced.acceptedMetrics().at("balance.free_residual_l2")<1e-11,"Free residual balance failed");
        // One strip, one outlet face: under MPI2 only one rank can own the
        // constrained true DOFs. RHS lifting still applies a collective A*x.
        MeshRegistry strip_meshes;MeshConfig strip;strip.name="strip";strip.nx=1;strip.ny=8;strip.parallel=true;
        strip_meshes.create(strip,runtime.communicator());FieldRegistry strip_fields;
        FieldConfig sf;sf.name="s";sf.mesh="strip";sf.order=1;sf.unit="1";sf.quantity="scalar";sf.initial_value=0.;strip_fields.create(sf,strip_meshes);
        SystemConfig system;system.name="one_sided_lifting";system.equation.fields={"s"};
        KernelConfig sk;sk.name="diffusion";sk.type="diffusion";sk.test_field=sk.trial_field="s";sk.coefficient.type="constant";sk.coefficient.value=1.;system.equation.kernels={sk};
        BoundaryConfig sb;sb.name="outlet";sb.type="dirichlet";sb.field="s";sb.attributes={3};sb.value=1.;system.equation.boundary_conditions={sb};
        system.solver.relative_tolerance=1e-12;system.solver.absolute_tolerance=1e-14;
        ComponentRegistry registry;CouplingGraph graph;graph.bindFields(strip_fields);CoefficientRegistry coefficients;
        auto solved=registry.buildSystem(system,strip_fields,runtime,graph,coefficients);
        const double local_constraints=solved->diagnostics().at("essential_flux_tdofs");
        if(runtime.size()==2)require(runtime.min(local_constraints)==0.&&runtime.max(local_constraints)>0.,"Strip must exercise an unconstrained rank");
        require(solved->solve(),"Collective one-sided Dirichlet lifting failed");
        mfem::Vector error(strip_fields.get("s").solution());error-=1.;
        require(norm(error,runtime)<1e-10,"Collective boundary lift has the wrong solution");
        if(runtime.isRoot())std::cout<<"Boundary trace/normal/material/JVP/tangent passed\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
