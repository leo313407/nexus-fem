#include "nexus/discretization/rt_l2_divergence.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/solver/pressure_solver_service.hpp"
#include <cmath>
#include <iostream>
int main(int argc,char** argv)
{
    Nexus::RuntimeContext runtime(argc,argv,argc>1 ? argv[1] : "cpu");
    // MFEM Chebyshev retains references used by Setup(): the factory must own them.
    mfem::DenseMatrix primary(2); primary=0.0; primary(0,0)=2; primary(1,1)=4;
    mfem::Array<int> offsets({0,2,3});
    std::unique_ptr<Nexus::PressurePreconditioner> pc;
    {
        mfem::Vector diagonal(2),schur(1); diagonal[0]=2;diagonal[1]=4;schur=2.0;
        Nexus::SolverConfig config;config.preconditioner="mass_schur_chebyshev";config.chebyshev_order=3;
        pc=Nexus::PressureSolverService::createDiagonal(config,offsets,primary,diagonal,schur,false,
            {"lifetime_test","positive_diagonal",false,false,true});
    }
    dynamic_cast<mfem::OperatorChebyshevSmoother&>(pc->op().GetDiagonalBlock(0)).Setup();
    mfem::Vector rhs(3),answer(3);rhs=1.0;pc->op().Mult(rhs,answer);
    const double* values=answer.HostRead();
    if(!std::isfinite(values[0]) || values[0]<=0 || values[1]<=0 || std::abs(values[2]-0.5)>1e-14) return 1;
    std::cout << "preconditioner_owned_diagonal=1\n";
    for(int order=1;order<=3;++order) {
        auto mesh=mfem::Mesh::MakeCartesian2D(16,16,mfem::Element::QUADRILATERAL,true,1.3,0.7);
        mfem::RT_FECollection rt(order,2); mfem::L2_FECollection l2(order,2);
        mfem::FiniteElementSpace u(&mesh,&rt),p(&mesh,&l2);
        mfem::MixedBilinearForm reference(&u,&p),candidate(&u,&p);
        reference.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        candidate.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
        reference.AddDomainIntegrator(new mfem::VectorFEDivergenceIntegrator);
        auto* integrator=new Nexus::RtL2DivergenceIntegrator;
        candidate.AddDomainIntegrator(integrator);
        reference.Assemble(); candidate.Assemble();
        mfem::Array<int> empty; mfem::OperatorPtr a,b;
        reference.FormRectangularSystemMatrix(empty,empty,a);
        candidate.FormRectangularSystemMatrix(empty,empty,b);
        mfem::Vector x(u.GetTrueVSize()),z(p.GetTrueVSize()),ax(z.Size()),bx(z.Size()),atz(x.Size()),btz(x.Size());
        x.Randomize(123); z.Randomize(456); x.UseDevice(true); z.UseDevice(true);
        a->Mult(x,ax);b->Mult(x,bx);a->MultTranspose(z,atz);b->MultTranspose(z,btz);
        const double adjoint=std::abs(bx*z-x*btz)/std::max(1.0,std::abs(bx*z));
        bx-=ax; btz-=atz;
        const double forward=bx.Norml2()/ax.Norml2(),transpose=btz.Norml2()/atz.Norml2();
        std::cout << "order=" << order << " split=" << integrator->usesSplitAction()
                  << " forward=" << forward << " transpose=" << transpose << " adjoint=" << adjoint << '\n';
        if(forward>1e-12 || transpose>1e-12 || adjoint>1e-12 ||
           integrator->usesSplitAction()!=runtime.usesDevice()) return 1;
    }
    return 0;
}
