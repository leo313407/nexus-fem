#pragma once

#include "mfem.hpp"

#include <memory>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace Nexus {

enum class ConservationMode {
    None,
    GlobalIntegral,
    InterfaceFlux
};

enum class OutsidePolicy {
    Error,
    Zero,
    Constant
};

class TransferOperator {
public:
    virtual ~TransferOperator() = default;
    virtual void setup(const mfem::FiniteElementSpace& source,
                       const mfem::FiniteElementSpace& target) = 0;
    virtual void apply(const mfem::GridFunction& source,
                       mfem::GridFunction& target) const = 0;
    virtual const char* type() const = 0;
    virtual const char* conservation() const = 0;
    virtual std::map<std::string, double> diagnostics() const { return {}; }
    virtual bool hasVolumeDiagnostic() const { return true; }
};

class SameTopologyTransfer final : public TransferOperator {
public:
    explicit SameTopologyTransfer(ConservationMode conservation = ConservationMode::None)
        : conservation_(conservation) {}
    void setup(const mfem::FiniteElementSpace& source,
               const mfem::FiniteElementSpace& target) override;
    void apply(const mfem::GridFunction& source,
               mfem::GridFunction& target) const override;
    const char* type() const override { return "same_topology_device_matrix"; }
    const char* conservation() const override
    { return conservation_ == ConservationMode::GlobalIntegral ? "global_integral" : "none"; }

private:
    std::unique_ptr<mfem::SparseMatrix> interpolation_;
    int source_scalar_dofs_ = 0;
    int target_scalar_dofs_ = 0;
    int vector_dimension_ = 1;
    ConservationMode conservation_;
    double target_volume_ = 0.0;
};

class FindPointsTransfer final : public TransferOperator {
public:
    explicit FindPointsTransfer(ConservationMode conservation = ConservationMode::None,
                                OutsidePolicy outside_policy = OutsidePolicy::Error,
                                double outside_value = 0.0)
        : conservation_(conservation), outside_policy_(outside_policy),
          outside_value_(outside_value) {}
    void setup(const mfem::FiniteElementSpace& source,
               const mfem::FiniteElementSpace& target) override;
    void apply(const mfem::GridFunction& source,
               mfem::GridFunction& target) const override;
    const char* type() const override { return "gslib_nodal"; }
    const char* conservation() const override
    { return conservation_ == ConservationMode::GlobalIntegral ? "global_integral" : "none"; }
    std::map<std::string, double> diagnostics() const override;

private:
    const mfem::FiniteElementSpace* target_ = nullptr;
    std::unique_ptr<mfem::FindPointsGSLIB> finder_;
    std::vector<mfem::Array<int>> target_dofs_;
    std::vector<int> point_offsets_;
    std::unique_ptr<mfem::SparseMatrix> scatter_;
    std::unique_ptr<mfem::SparseMatrix> point_mask_;
    mutable mfem::Vector point_values_;
    mutable mfem::Vector masked_point_values_;
    mfem::Vector outside_values_;
    int target_scalar_dofs_count_ = 0;
    int point_count_ = 0;
    int vector_dimension_ = 1;
    ConservationMode conservation_;
    OutsidePolicy outside_policy_;
    double outside_value_ = 0.0;
    int found_count_ = 0;
    int boundary_count_ = 0;
    int outside_count_ = 0;
    double target_volume_ = 0.0;
};

class BoundaryTraceTransfer final : public TransferOperator {
public:
    explicit BoundaryTraceTransfer(std::vector<int> target_boundary_attributes)
        : target_boundary_attributes_(std::move(target_boundary_attributes)) {}
    void setup(const mfem::FiniteElementSpace& source,
               const mfem::FiniteElementSpace& target) override;
    void apply(const mfem::GridFunction& source,
               mfem::GridFunction& target) const override;
    const char* type() const override { return "boundary_trace_gslib"; }
    const char* conservation() const override { return "none"; }
    std::map<std::string, double> diagnostics() const override;
    bool hasVolumeDiagnostic() const override { return false; }

private:
    std::vector<int> target_boundary_attributes_;
    std::unique_ptr<mfem::FindPointsGSLIB> finder_;
    std::unique_ptr<mfem::SparseMatrix> scatter_;
    mutable mfem::Vector point_values_;
    int point_count_ = 0;
    int target_scalar_dofs_ = 0;
    int vector_dimension_ = 1;
    int boundary_point_count_ = 0;
};

class InterfaceFluxTransfer final : public TransferOperator {
public:
    InterfaceFluxTransfer(std::vector<int> source_boundary_attributes,
                          std::vector<int> target_boundary_attributes)
        : source_boundary_attributes_(std::move(source_boundary_attributes)),
          target_boundary_attributes_(std::move(target_boundary_attributes)) {}
    void setup(const mfem::FiniteElementSpace& source,
               const mfem::FiniteElementSpace& target) override;
    void apply(const mfem::GridFunction& source,
               mfem::GridFunction& target) const override;
    const char* type() const override { return "interface_flux_gslib_quadrature"; }
    const char* conservation() const override { return "interface_flux"; }
    std::map<std::string, double> diagnostics() const override;
    bool hasVolumeDiagnostic() const override { return false; }

private:
    double boundaryIntegral(const mfem::GridFunction& field,
                            const std::vector<int>& attributes) const;
    std::vector<int> source_boundary_attributes_;
    std::vector<int> target_boundary_attributes_;
    const mfem::FiniteElementSpace* source_ = nullptr;
    const mfem::FiniteElementSpace* target_ = nullptr;
    std::unique_ptr<mfem::FindPointsGSLIB> finder_;
    std::unique_ptr<mfem::SparseMatrix> scatter_;
    mutable mfem::Vector point_values_;
    std::vector<int> target_boundary_dofs_;
    int point_count_ = 0;
    mutable double source_flux_integral_ = 0.0;
    mutable double target_flux_integral_ = 0.0;
    mutable double conservation_residual_ = 0.0;
};

} // namespace Nexus
