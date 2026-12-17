#include "nexus/coupling/quadrature_coefficient.hpp"

#include <stdexcept>

namespace Nexus {
QuadratureDataCoefficient::QuadratureDataCoefficient(
    mfem::FiniteElementSpace& target_space, const mfem::GridFunction& first,
    const mfem::GridFunction* second)
    : space_(std::make_unique<mfem::QuadratureSpace>(
          *target_space.GetMesh(), mfem::MassIntegrator::GetRule(
              *target_space.GetTypicalFE(), *target_space.GetTypicalFE(),
              *target_space.GetMesh()->GetTypicalElementTransformation()))),
      first_source_(first), second_source_(second), first_(*space_), second_(*space_),
      data_(*space_), coefficient_(data_)
{
    if (!first.FESpace() || first.FESpace()->GetVDim() != 1) {
        throw std::runtime_error(
            "Quadrature data coefficient requires a scalar source field");
    }
    if (second) {
        if (!second->FESpace() || second->FESpace()->GetVDim() != 1) {
            throw std::runtime_error(
                "Quadrature data coefficient requires scalar source fields");
        }
    }
    refresh();
}

void QuadratureDataCoefficient::refresh()
{
    first_.ProjectGridFunction(first_source_);
    data_ = first_;
    if (second_source_) { second_.ProjectGridFunction(*second_source_); }
}

} // namespace Nexus

namespace Nexus {
std::unique_ptr<StateSnapshot> QuadratureDataCoefficient::checkpointState() {
    const mfem::Vector first(first_),second(second_),data(data_);const auto* mesh=space_->GetMesh();const auto sequence=mesh->GetSequence(),nodes=mesh->GetNodesSequence();
    return stateSnapshot([this,first,second,data,mesh,sequence,nodes]{
        if(space_->GetMesh()!=mesh||mesh->GetSequence()!=sequence||mesh->GetNodesSequence()!=nodes||first_.Size()!=first.Size()||second_.Size()!=second.Size()||data_.Size()!=data.Size())throw std::runtime_error("Quadrature coefficient layout changed during transaction");
        first_=first;second_=second;data_=data;
    });
}
}
