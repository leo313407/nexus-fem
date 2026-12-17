#pragma once
#include "nexus/coefficient/scalar_coefficient.hpp"
#include "nexus/material/local_property_batch.hpp"
namespace Nexus {
class Field;
class CouplingGraph;
struct FrozenCoefficientInput {
    // Empty dependency selects the target field. Nonempty selects a declared
    // legacy transfer dependency; the transfer graph rejects ambiguous edges.
    std::string dependency;
    std::string quantity;
};
std::unique_ptr<ScalarCoefficient> bindFrozenCoefficient(const CoefficientConfig &,
                                                         mfem::FiniteElementSpace &, Field &,
                                                         CouplingGraph &, const std::string &target,
                                                         std::vector<FrozenCoefficientInput>,
                                                         std::shared_ptr<const LocalResponse>);
// Value-only legacy coefficient bridge. The caller supplies a physical response;
// this service owns quadrature, capture, projection, revision and rollback.
class FrozenResponseCoefficient : public ScalarCoefficient {
  public:
    FrozenResponseCoefficient(mfem::FiniteElementSpace &, std::shared_ptr<const LocalResponse>,
                              std::vector<const mfem::GridFunction *>);
    mfem::Coefficient &coefficient() override {
        return coefficient_;
    }
    bool usesQuadratureData() const override {
        return true;
    }
    CoefficientExecutionKind executionKind() const noexcept override {
        return CoefficientExecutionKind::Native;
    }
    const mfem::QuadratureFunction &data() const {
        return data_;
    }
    void update(const CoefficientUpdateContext &) override;
    std::unique_ptr<StateSnapshot> checkpointState() override;
    std::uint64_t refreshCount() const noexcept {
        return refresh_count_;
    }

  private:
    std::unique_ptr<mfem::QuadratureSpace> space_;
    mfem::QuadratureFunction data_;
    mfem::QuadratureFunctionCoefficient coefficient_;
    std::shared_ptr<LocalPropertyBatch> batch_;
    std::uint64_t revision_ = 0, refresh_count_ = 0;
};
} // namespace Nexus
