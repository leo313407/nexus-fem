#pragma once
#include "mfem.hpp"
#include <vector>

namespace Nexus {
// Immutable, channel-independent data for one scalar H1 space and rule.
// Stores shared reference shapes/gradients and compact per-element inverse
// Jacobians (collapsed to 1 per element on affine meshes), plus verified 1D
// tensor-product tables for CPU sum-factorization.
class H1QuadratureData {
public:
    H1QuadratureData(mfem::FiniteElementSpace&, const mfem::IntegrationRule&, bool gradients = true);
    static bool supports(const mfem::FiniteElementSpace&);
    bool matches(const mfem::FiniteElementSpace&, const mfem::IntegrationRule&) const;
    const mfem::ElementRestrictionOperator& restriction() const { return *restriction_; }
    int elements() const { return ne_; }
    int dofsPerElement() const { return nd_; }
    int pointsPerElement() const { return nq_; }
    int dimension() const { return dim_; }
    int refDimension() const { return ref_dim_; }
    const mfem::Vector& shape() const { return shape_; }
    bool hasGradients() const { return gradients_; }
    const mfem::Vector& gradient() const { return inv_jacobian_; }
    const mfem::Vector& refGradient() const { return ref_gradient_; }
    const mfem::Vector& invJacobian() const { return inv_jacobian_; }
    bool isAffine() const { return affine_; }
    bool isTensor() const { return tensor_; }
    int dofs1D() const { return nd1_; }
    int points1D() const { return nq1_; }
    const std::vector<int>& lexToNative() const { return lex_to_native_; }
    const std::vector<double>& shape1D() const { return b1d_; }
    const std::vector<double>& grad1D() const { return g1d_; }
    const mfem::Vector& weights() const { return weights_; }
    const mfem::Array<int>& attributes() const { return attributes_; }
private:
    const mfem::FiniteElementSpace* space_;
    const mfem::IntegrationRule* rule_;
    const mfem::ElementRestrictionOperator* restriction_;
    bool gradients_;
    bool affine_ = false;
    bool tensor_ = false;
    int ne_ = 0, nd_ = 0, nq_ = 0, dim_ = 0, ref_dim_ = 0, nd1_ = 0, nq1_ = 0;
    long space_sequence_, mesh_sequence_, nodes_sequence_;
    mfem::Vector shape_, ref_gradient_, inv_jacobian_, weights_;
    mfem::Array<int> attributes_;
    std::vector<int> lex_to_native_;
    std::vector<double> b1d_, g1d_;
};
} // namespace Nexus
