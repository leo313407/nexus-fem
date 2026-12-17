#pragma once
#include "mfem.hpp"
#include <cmath>
#include <stdexcept>
#include <memory>
namespace Nexus {
// Explicit host construction of QData; backend operators still consume native
// quadrature arrays. This is not a device-to-host callback during operator use.
class HostProjectedScalarCoefficient final:public mfem::Coefficient {
public:
    explicit HostProjectedScalarCoefficient(std::shared_ptr<mfem::Coefficient> value):value_(std::move(value)){}
    double Eval(mfem::ElementTransformation& tr,const mfem::IntegrationPoint& point)override{return value_->Eval(tr,point);}
    void SetTime(double time)override{mfem::Coefficient::SetTime(time);value_->SetTime(time);}
    void Project(mfem::QuadratureFunction& values)override{values.HostWrite();mfem::Coefficient::Project(values);}
private:std::shared_ptr<mfem::Coefficient> value_;
};
// MFEM's fallback projections write through raw host matrix/column views.
// Establish the consumer's host-write plane before those views are created.
inline void projectHostVector(mfem::VectorCoefficient& coefficient,mfem::QuadratureFunction& values) {
    values.HostWrite();coefficient.mfem::VectorCoefficient::Project(values);
}
class HostScalarVectorProductCoefficient final:public mfem::ScalarVectorProductCoefficient {
public:
    using mfem::ScalarVectorProductCoefficient::ScalarVectorProductCoefficient;
    using mfem::ScalarVectorProductCoefficient::Eval;
    void Eval(mfem::Vector& value,mfem::ElementTransformation& tr,const mfem::IntegrationPoint& point)override{
        const double scalar=GetACoef()?GetACoef()->Eval(tr,point):GetAConst();
        if(!std::isfinite(scalar))throw std::runtime_error("Nonfinite scalar factor in coefficient product");
        mfem::Vector vector(GetVDim());vector.UseDevice(false);GetBCoef()->Eval(vector,tr,point);
        value.SetSize(GetVDim());value.UseDevice(false);auto* output=value.HostWrite();const auto* input=vector.HostRead();
        for(int i=0;i<GetVDim();++i){if(!std::isfinite(input[i]))throw std::runtime_error("Nonfinite vector factor in coefficient product");output[i]=scalar*input[i];}
    }
    void Project(mfem::QuadratureFunction& values)override{projectHostVector(*this,values);}
};
class HostOuterProductCoefficient final:public mfem::OuterProductCoefficient {
public:
    using mfem::OuterProductCoefficient::OuterProductCoefficient;
    void Project(mfem::QuadratureFunction& values,bool transpose=false)override{
        values.HostWrite();mfem::MatrixCoefficient::Project(values,transpose);
    }
};
}
