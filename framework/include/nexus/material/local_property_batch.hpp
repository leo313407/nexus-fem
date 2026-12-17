#pragma once
#include "nexus/equation/equation_definition.hpp"
#include "nexus/coefficient/scalar_coefficient.hpp"

namespace Nexus {

// Frozen scalar field dependencies evaluated together at volume quadrature
// points. capture() is the explicit snapshot boundary; adapters never read a
// changing trial field. Current-state derivatives use LocalContribution instead.
class LocalPropertyBatch : public std::enable_shared_from_this<LocalPropertyBatch> {
public:
    class Impl;
    LocalPropertyBatch(std::shared_ptr<const LocalResponse>,
                       std::vector<const mfem::GridFunction*> sources, int outputs);
    // Managed field sources use explicit Snapshot or Accepted views. Current
    // belongs to LocalContribution and is rejected by this frozen service.
    LocalPropertyBatch(std::shared_ptr<const LocalResponse>,const std::vector<FieldRead>&,
                       FieldRegistry&,int outputs);
    const mfem::GridFunction& source(std::size_t) const;
    ~LocalPropertyBatch();
    void capture();
    void rebind(std::vector<const mfem::GridFunction*>);
    void response(std::shared_ptr<const LocalResponse>);
    std::unique_ptr<StateSnapshot> checkpointState();
    void project(int output, mfem::QuadratureFunction&);
    double evaluate(int output, mfem::ElementTransformation&, const mfem::IntegrationPoint&) const;
    std::shared_ptr<mfem::Coefficient> coefficient(int output);
    std::uint64_t revision() const;
    std::uint64_t projections() const;
private:
    std::unique_ptr<Impl> impl_;
};
} // namespace Nexus
