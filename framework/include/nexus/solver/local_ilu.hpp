#pragma once

#include "nexus/config/case_config.hpp"
#include "mfem.hpp"
#include <string>

namespace Nexus {

// A block-local ILU approximation to the assembled diagonal tangent. The true
// operator remains unchanged (including off-diagonal and PA actions).
class LocalILU final : public mfem::HypreILU {
public:
    LocalILU(const LocalILUConfig& config, const mfem::HypreParMatrix& matrix,
             std::string identity);
    using mfem::HypreILU::Setup;
    using mfem::HypreILU::Mult;
    void Setup(const mfem::HypreParVector& b, mfem::HypreParVector& x) const override;
    void Mult(const mfem::HypreParVector& b, mfem::HypreParVector& x) const override;
    void Mult(const mfem::Vector& b, mfem::Vector& x) const override;
private:
    std::string identity_;
};

} // namespace Nexus
