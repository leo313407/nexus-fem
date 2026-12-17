#pragma once
#include "mfem.hpp"
namespace Nexus {
// PA action split at quadrature points to avoid large per-thread tensor arrays.
// MFEM continues to own full assembly and the exact ADAt diagonal algorithm.
class RtL2DivergenceIntegrator final : public mfem::VectorFEDivergenceIntegrator {
public:
    using mfem::VectorFEDivergenceIntegrator::AssemblePA;
    bool usesSplitAction() const { return split_; }
    void AssemblePA(const mfem::FiniteElementSpace&, const mfem::FiniteElementSpace&) override;
    void AddMultPA(const mfem::Vector&, mfem::Vector&) const override;
    void AddMultTransposePA(const mfem::Vector&, mfem::Vector&) const override;
private:
    bool split_ = false;
    int ne_=0, nd_=0, nq_=0, nl_=0;
    mfem::Vector rt_basis_, l2_basis_, weights_;
    mutable mfem::Vector work_;
};
}
