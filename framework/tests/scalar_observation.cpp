#include "nexus/diagnostics/scalar_l2_observation.hpp"
#include "nexus/diagnostics/scalar_integral.hpp"
#include "nexus/diagnostics/domain_integral.hpp"
#include "nexus/coefficient/expression_scalar_coefficient.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cmath>
#include <iostream>
int main(int argc,char** argv) {
    Nexus::RuntimeContext runtime(argc,argv,argc>1?argv[1]:"cpu","round_robin_shared");
    Nexus::ScalarL2Observation error;Nexus::ScalarIntegral integral;
    for(auto geometry:{mfem::Element::QUADRILATERAL,mfem::Element::TRIANGLE}) {
        auto serial=mfem::Mesh::MakeCartesian2D(4,4,geometry,true,1.,1.);
        mfem::ParMesh mesh(runtime.communicator(),serial);
        mfem::H1_FECollection collection(2,2);mfem::ParFiniteElementSpace space(&mesh,&collection);
        mfem::ParGridFunction field(&space);mfem::FunctionCoefficient f([](const mfem::Vector& x){return x[0]+x[1];});
        Nexus::ExpressionScalarCoefficient exact("x*x+sin(y)+t",{},2);
        for(int step=0;step<5;++step) {
            if(step==2){mesh.UniformRefinement();space.Update();field.Update();}
            if(step==3) {
                mesh.SetCurvature(2);
                mfem::VectorFunctionCoefficient transform(2,[](const mfem::Vector& x,mfem::Vector& y){y.SetSize(2);y[0]=1.1*x[0];y[1]=x[1]+.03*x[0]*x[1];});
                mesh.Transform(transform);mesh.NodesUpdated();
            }
            field.ProjectCoefficient(f);field*=step+1.;exact.setTime(.17*step);
            const double reference=field.ComputeL2Error(exact.coefficient());
            const double actual=error.evaluate(field,exact.coefficient());
            mfem::ParGridFunction zero(&space);zero=0.;
            const double reference_norm=zero.ComputeL2Error(exact.coefficient());
            const double relative=error.evaluate(field,exact.coefficient(),-1,true);
            if(std::abs(relative-reference/reference_norm)>2e-12*std::max(1.,relative))throw std::runtime_error("Relative L2 failed after time/geometry/space change");
            if(std::abs(actual-reference)>2e-12*std::max(1.,reference))throw std::runtime_error("Batched L2 differs from direct MFEM quadrature");
            const double i=Nexus::domainIntegral(field),j=integral.evaluate(field);
            if(std::abs(i-j)>2e-12*std::max(1.,std::abs(i)))throw std::runtime_error("Cached integral differs");
            mfem::Vector weak;field.GetTrueDofs(weak);auto paired=Nexus::constantTestPairings(space,{&weak,&weak});
            mfem::ParGridFunction one(&space);one=1.;mfem::Vector true_one;one.GetTrueDofs(true_one);
            const double expected=mfem::InnerProduct(space.GetComm(),true_one,weak);
            for(double v:paired)if(std::abs(v-expected)>2e-12*std::max(1.,std::abs(expected)))throw std::runtime_error("Batched constant test differs");
        }
    }
    if(runtime.isRoot())std::cout<<"observation value, time, geometry/refinement, space rebind and batched pairing passed\n";
}
