#include "nexus/coefficient/expression_scalar_coefficient.hpp"
#include "mfem.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void close(double actual,double expected,const char* what) {
    if(!std::isfinite(actual)||std::abs(actual-expected)>1.e-12)
        throw std::runtime_error(std::string(what)+": "+std::to_string(actual)+
                                 " != "+std::to_string(expected));
}
}

int main(int argc,char** argv) {
    try {
        const char* backend=argc>1?argv[1]:"cpu";
        mfem::Device device(backend);
        auto mesh=mfem::Mesh::MakeCartesian2D(2,1,mfem::Element::QUADRILATERAL);
        mesh.GetElement(0)->SetAttribute(1);mesh.GetElement(1)->SetAttribute(2);
        mesh.SetAttributes();
        mfem::H1_FECollection fec(1,2);mfem::FiniteElementSpace space(&mesh,&fec);
        mfem::QuadratureSpace quadrature(&mesh,3);mfem::QuadratureFunction projected(&quadrature);
        Nexus::RegionalTimeCoefficient owner("(t>0 && t<1)?0.146499:0.15;0.05");
        auto& coefficient=owner.coefficient();
        auto& regional=dynamic_cast<mfem::PWConstCoefficient&>(coefficient);
        auto& revised=dynamic_cast<Nexus::RevisedCoefficient&>(coefficient);
        const auto initial_revision=revised.revision();
        auto check=[&](double time,double expected,std::uint64_t revision) {
            owner.setTime(time);
            if(revised.revision()!=revision)throw std::runtime_error("incorrect coefficient revision");
            // Project BEFORE all host accesses, as in PA operator + full PC.
            coefficient.Project(projected);
            const auto* data=projected.HostRead();
            const int nq=quadrature.GetIntRule(0).GetNPoints();
            for(int i=0;i<projected.Size();++i)close(data[i],i<nq?expected:.05,"device projection");
            close(regional(1),expected,"host observation");close(regional(2),.05,"unchanged region");
            auto& tr=*mesh.GetElementTransformation(0);
            const auto& ip=mfem::Geometries.GetCenter(mfem::Geometry::SQUARE);
            close(coefficient.Eval(tr,ip),expected,"host Eval after projection");
            mfem::BilinearForm full(&space);full.AddDomainIntegrator(new mfem::MassIntegrator(coefficient));
            full.Assemble();full.Finalize();
            mfem::Vector ones(space.GetVSize()),out(space.GetVSize());ones=1.;
            full.Mult(ones,out);
            close(out.Sum(),.5*(expected+.05),"assembled mass integral");
            mfem::BilinearForm pa(&space);pa.SetAssemblyLevel(mfem::AssemblyLevel::PARTIAL);
            pa.AddDomainIntegrator(new mfem::MassIntegrator(coefficient));pa.Assemble();
            pa.Mult(ones,out);close(out.Sum(),.5*(expected+.05),"PA mass integral");
            owner.setTime(time);
            if(revised.revision()!=revision)throw std::runtime_error("projection invalidated unchanged coefficient");
        };
        check(0.,.15,initial_revision);
        check(.1,.146499,initial_revision+1);
        check(.4,.146499,initial_revision+1); // plateau must permit PC reuse
        auto saved=owner.checkpointState();
        check(1.,.15,initial_revision+2); // returning to the original value must update device data
        saved->restore();
        check(.4,.146499,initial_revision+3); // restored time and values, monotone revision
        check(1.2,.15,initial_revision+4);
        std::cout<<"regional time host/PA/full/observation/revision/restore passed on "<<backend<<'\n';
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
