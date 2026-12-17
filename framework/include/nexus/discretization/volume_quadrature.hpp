#pragma once
#include "nexus/equation/equation_definition.hpp"
#include <memory>
#include "nexus/discretization/h1_quadrature_data.hpp"

namespace Nexus {

// Physical VALUE/GRAD/DIV evaluation and its weighted transpose. This is a
// numerical space service, shared by constitutive laws, mixed terms and local
// dynamics. Uniform scalar H1/L2 and tensor H(div) spaces are supported.
class VolumeQuadrature {
public:
    VolumeQuadrature(mfem::FiniteElementSpace&, const mfem::IntegrationRule&,
                     std::vector<TestChannel> channels,
                     std::shared_ptr<const H1QuadratureData> data = {}, bool boundary = false);
    static std::shared_ptr<const H1QuadratureData> sharedData(
        mfem::FiniteElementSpace&, const mfem::IntegrationRule&, bool gradients = true);
    const H1QuadratureData* sharedData() const { return h1_.get(); }
    int points() const { return weights().Size(); }
    int pointsPerElement() const { return nq_; }
    int channels() const { return static_cast<int>(channels_.size()); }
    const mfem::Array<int>& attributes() const { return h1_ ? h1_->attributes() : attributes_; }
    const mfem::Array<int>& regionAttributes() const { return boundary_ ? boundary_attributes_ : attributes(); }
    int elements() const { return ne_; }
    int volumeElement(int e) const { return boundary_ ? volume_elements_[e] : e; }
    void interpolate(const mfem::Vector& state, mfem::Vector& values) const;
    void integrate(const mfem::Vector& values, mfem::Vector& result) const;
    // Dense compatibility view is materialized only by explicit assembly.
    const mfem::Vector& basis() const;
    const mfem::Vector& weights() const { return h1_ ? h1_->weights() : weights_; }
    int dofsPerElement() const { return nd_; }
    mfem::FiniteElementSpace& space() const { return space_; }
    const mfem::Operator* prolongation() const { return prolongation_; }
    const mfem::Array<int>& dofs() const { return dofs_; }
    const mfem::Array<int>& scatterOffsets() const { return scatter_offsets_; }
    const mfem::Array<int>& scatterIndices() const { return scatter_indices_; }
    const mfem::Array<int>& channelIndices() const { return channel_indices_; }
    const std::vector<TestChannel>& channelsSpec() const { return channels_; }
private:
    mfem::FiniteElementSpace& space_;
    const mfem::Operator* prolongation_;
    std::vector<TestChannel> channels_;
    int nd_, nq_, ne_;
    mfem::Array<int> dofs_, scatter_offsets_, scatter_indices_, attributes_;
    bool boundary_ = false;
    mfem::Array<int> volume_elements_, boundary_attributes_;
    std::shared_ptr<const H1QuadratureData> h1_;
    mfem::Array<int> channel_indices_;
    mutable mfem::Vector basis_;
    mfem::Vector weights_;
    void interpolateH1(const mfem::Vector&, mfem::Vector&) const;
    void integrateH1(const mfem::Vector&, mfem::Vector&) const;
    mutable mfem::Vector local_, element_;
};
} // namespace Nexus
