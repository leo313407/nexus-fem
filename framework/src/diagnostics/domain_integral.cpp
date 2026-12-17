#include "nexus/diagnostics/domain_integral.hpp"

#include <mpi.h>

#include <stdexcept>
#include <memory>

namespace Nexus {
namespace {

mfem::Vector integrationWeights(const mfem::FiniteElementSpace& space)
{
    mfem::ConstantCoefficient one(1.0);
    auto* mutable_space = const_cast<mfem::FiniteElementSpace*>(&space);
    mfem::LinearForm form(mutable_space);
    form.AddDomainIntegrator(new mfem::DomainLFIntegrator(one));
    form.Assemble();
    return mfem::Vector(form);
}

double reduce(const mfem::FiniteElementSpace& space, double local)
{
    const auto* parallel = dynamic_cast<const mfem::ParFiniteElementSpace*>(&space);
    if (!parallel) { return local; }
    double global = 0.0;
    MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, parallel->GetComm());
    return global;
}

} // namespace

double domainIntegral(const mfem::GridFunction& field)
{
    if (!field.FESpace()) { throw std::runtime_error("Cannot integrate a field without a finite-element space"); }
    const mfem::Vector weights = integrationWeights(*field.FESpace());
    return reduce(*field.FESpace(), weights * field);
}

double weightedDomainIntegral(const mfem::GridFunction& field,mfem::Coefficient& weight,double reference) {
    if(!field.FESpace()||field.VectorDim()!=1)throw std::runtime_error("Weighted integration requires a scalar field");
    auto& space=*const_cast<mfem::FiniteElementSpace*>(field.FESpace());
    mfem::QuadratureSpace quadrature(*space.GetMesh(),mfem::MassIntegrator::GetRule(*space.GetTypicalFE(),*space.GetTypicalFE(),*space.GetMesh()->GetTypicalElementTransformation()));
    mfem::QuadratureFunction coefficient(quadrature),values(quadrature);weight.Project(coefficient);values.ProjectGridFunction(field);
    values-=reference;values*=coefficient;return values.Integrate();
}
std::vector<double> constantTestPairings(const mfem::FiniteElementSpace& space,const std::vector<const mfem::Vector*>& weak) {
    if(space.GetVDim()!=1||space.GetTypicalFE()->GetRangeType()!=mfem::FiniteElement::SCALAR)
        throw std::runtime_error("Constant weak test requires a scalar true-DOF vector");
    for(const auto* v:weak)if(!v||v->Size()!=space.GetTrueVSize())throw std::runtime_error("Weak vector size mismatch");
    auto* mutable_space=const_cast<mfem::FiniteElementSpace*>(&space);std::unique_ptr<mfem::GridFunction> one;
    if(auto* parallel=dynamic_cast<mfem::ParFiniteElementSpace*>(mutable_space))one=std::make_unique<mfem::ParGridFunction>(parallel);
    else one=std::make_unique<mfem::GridFunction>(mutable_space);
    *one=1.0;mfem::Vector values;one->GetTrueDofs(values);
    std::vector<double> result;for(const auto* v:weak)result.push_back(values*(*v));
    if(const auto* parallel=dynamic_cast<const mfem::ParFiniteElementSpace*>(&space))
        MPI_Allreduce(MPI_IN_PLACE,result.data(),static_cast<int>(result.size()),MPI_DOUBLE,MPI_SUM,parallel->GetComm());
    return result;
}
double constantTestPairing(const mfem::FiniteElementSpace& space,const mfem::Vector& weak) {
    return constantTestPairings(space,{&weak}).front();
}

double domainVolume(const mfem::FiniteElementSpace& space)
{
    const mfem::Vector weights = integrationWeights(space);
    const double* data = weights.HostRead();
    double local = 0.0;
    for (int i = 0; i < weights.Size(); ++i) { local += data[i]; }
    return reduce(space, local);
}

void requireCompatibleDistribution(const mfem::FiniteElementSpace& source,
                                   const mfem::FiniteElementSpace& target)
{
    const auto* parallel_source = dynamic_cast<const mfem::ParFiniteElementSpace*>(&source);
    const auto* parallel_target = dynamic_cast<const mfem::ParFiniteElementSpace*>(&target);
    if ((parallel_source == nullptr) != (parallel_target == nullptr)) {
        throw std::runtime_error(
            "Transfer cannot mix a replicated serial field with a distributed parallel field");
    }
    if (!parallel_source) { return; }
    int relation = MPI_UNEQUAL;
    MPI_Comm_compare(parallel_source->GetComm(), parallel_target->GetComm(), &relation);
    if (relation != MPI_IDENT && relation != MPI_CONGRUENT) {
        throw std::runtime_error("Transfer source and target communicators are not congruent");
    }
}

} // namespace Nexus
