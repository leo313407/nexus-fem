#pragma once

#include "mfem.hpp"

#include <memory>

namespace Nexus {

// Scalar H1 restriction and weighted volume test action on a uniform element
// topology. Values are point-major, gradients are indexed by point then axis.
class H1VolumeQuadrature {
public:
    H1VolumeQuadrature(mfem::FiniteElementSpace& space, const mfem::IntegrationRule& rule);

    int points() const { return elements_ * points_per_element_; }
    int dimension() const { return dimension_; }
    int pointsPerElement() const { return points_per_element_; }
    std::unique_ptr<mfem::SparseMatrix> assemble(const mfem::Vector& reaction,
                                                  const mfem::Vector& diffusivity,
                                                  const mfem::Vector& flux_derivative) const;
    void interpolate(const mfem::Vector& true_values, mfem::Vector& values,
                     mfem::Vector& gradients) const;
    void integrate(const mfem::Vector& values, const mfem::Vector& flux,
                   mfem::Vector& true_result) const;

private:
    mfem::FiniteElementSpace& space_;
    const mfem::Operator* prolongation_;
    const mfem::ElementRestrictionOperator* restriction_;
    int elements_;
    int dofs_per_element_;
    int points_per_element_;
    int dimension_;
    mfem::Vector basis_;
    mfem::Vector gradients_;
    mfem::Vector weights_;
    mutable mfem::Vector local_;
    mutable mfem::Vector element_;
};

} // namespace Nexus
