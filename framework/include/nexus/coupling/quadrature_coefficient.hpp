#pragma once

#include "mfem.hpp"
#include "nexus/state/state_transaction.hpp"

#include <memory>

namespace Nexus {

class QuadratureDataCoefficient {
public:
    QuadratureDataCoefficient(mfem::FiniteElementSpace& target_space,
                              const mfem::GridFunction& first,
                              const mfem::GridFunction* second = nullptr);

    mfem::Coefficient& coefficient() { return coefficient_; }
    const mfem::QuadratureFunction& first() const { return first_; }
    const mfem::QuadratureFunction& second() const { return second_; }
    mfem::QuadratureFunction& data() { return data_; }
    const mfem::QuadratureFunction& data() const { return data_; }
    void refresh();
    std::unique_ptr<StateSnapshot> checkpointState();

private:
    std::unique_ptr<mfem::QuadratureSpace> space_;
    const mfem::GridFunction& first_source_;
    const mfem::GridFunction* second_source_;
    mfem::QuadratureFunction first_;
    mfem::QuadratureFunction second_;
    mfem::QuadratureFunction data_;
    mfem::QuadratureFunctionCoefficient coefficient_;
};

} // namespace Nexus
