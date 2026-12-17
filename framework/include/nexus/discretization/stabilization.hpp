#pragma once
#include "mfem.hpp"
#include "nexus/coefficient/host_projection.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>
namespace Nexus {
// Optimal one-dimensional streamline test weighting, used by scalar transport
// templates independently of which conservation law supplies the coefficients.
class StreamlineTestVelocity final:public mfem::VectorCoefficient {
public:
    using mfem::VectorCoefficient::Eval;
    StreamlineTestVelocity(mfem::VectorCoefficient& velocity,mfem::Mesh& mesh,double diffusivity,double scale)
        :mfem::VectorCoefficient(velocity.GetVDim()),velocity_(velocity),mesh_(mesh),diffusivity_(diffusivity),scale_(scale){}
    void Project(mfem::QuadratureFunction& values)override{projectHostVector(*this,values);}
    void Eval(mfem::Vector& value,mfem::ElementTransformation& tr,const mfem::IntegrationPoint& ip)override {
        // Coefficient::Eval is a host callback. Its output may alias a column
        // of MFEM's host-side projection matrix; a device write to that alias
        // would not update the parent quadrature function's validity flags.
        value.UseDevice(false);
        velocity_.Eval(value,tr,ip);const double speed=value.Norml2();
        if(speed<=std::numeric_limits<double>::epsilon()){value=0.0;return;}
        const double h=mesh_.GetElementSize(&tr,1),pe=speed*h/(2*diffusivity_);
        const double limiter=pe<1e-3?pe/3:pe>50?1-1/pe:1/std::tanh(pe)-1/pe;
        value*=scale_*h*limiter/(2*speed);
    }
private:mfem::VectorCoefficient& velocity_;mfem::Mesh& mesh_;double diffusivity_,scale_;
};
struct ElementTransportNumbers {double minimum=0,maximum=0,mean=0;};
inline ElementTransportNumbers elementAdvectionDiffusionRatio(mfem::FiniteElementSpace& space,
    mfem::VectorCoefficient& velocity,double diffusivity) {
    if(!(diffusivity>0))throw std::runtime_error("Transport ratio requires positive diffusivity");
    auto& mesh=*space.GetMesh();double low=std::numeric_limits<double>::infinity(),high=0,sum=0;
    long long count=mesh.GetNE();mfem::Vector value(mesh.SpaceDimension());
    for(int element=0;element<mesh.GetNE();++element){auto* tr=mesh.GetElementTransformation(element);
        const auto& point=mfem::Geometries.GetCenter(mesh.GetElementBaseGeometry(element));velocity.Eval(value,*tr,point);
        const double ratio=value.Norml2()*mesh.GetElementSize(tr,1)/(2*diffusivity);low=std::min(low,ratio);high=std::max(high,ratio);sum+=ratio;}
    if(auto* parallel=dynamic_cast<mfem::ParFiniteElementSpace*>(&space)) {
        double global=0;long long global_count=0;const auto comm=parallel->GetComm();
        MPI_Allreduce(&low,&global,1,MPI_DOUBLE,MPI_MIN,comm);low=global;MPI_Allreduce(&high,&global,1,MPI_DOUBLE,MPI_MAX,comm);high=global;
        MPI_Allreduce(&sum,&global,1,MPI_DOUBLE,MPI_SUM,comm);sum=global;MPI_Allreduce(&count,&global_count,1,MPI_LONG_LONG,MPI_SUM,comm);count=global_count;
    }
    return {count?low:0,high,count?sum/count:0};
}

}
