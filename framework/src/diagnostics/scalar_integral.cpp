#include "nexus/diagnostics/scalar_integral.hpp"
#include "nexus/diagnostics/domain_integral.hpp"
#include "nexus/runtime/performance.hpp"
#include <cstdlib>
namespace Nexus {
double ScalarIntegral::evaluate(const mfem::GridFunction& field) {
    PerformanceScope scope("observation.scalar_integral");
    auto* space=field.FESpace();
    if(!space||space->GetVDim()!=1)throw std::runtime_error("Scalar integral requires a scalar field");
    if(std::getenv("NEXUS_DISABLE_BATCHED_OBSERVATIONS"))return domainIntegral(field);
    auto* mesh=space->GetMesh();
    if(space_!=space||space_sequence_!=space->GetSequence()||mesh_sequence_!=mesh->GetSequence()||nodes_sequence_!=mesh->GetNodesSequence()) {
        mfem::ConstantCoefficient one(1.);mfem::LinearForm weights(const_cast<mfem::FiniteElementSpace*>(space));
        weights.AddDomainIntegrator(new mfem::DomainLFIntegrator(one));weights.Assemble();weights_=weights;
        space_=space;space_sequence_=space->GetSequence();mesh_sequence_=mesh->GetSequence();nodes_sequence_=mesh->GetNodesSequence();
    }
    double value=weights_*field;
    if(auto* parallel=dynamic_cast<const mfem::ParFiniteElementSpace*>(space))MPI_Allreduce(MPI_IN_PLACE,&value,1,MPI_DOUBLE,MPI_SUM,parallel->GetComm());
    return value;
}
}
