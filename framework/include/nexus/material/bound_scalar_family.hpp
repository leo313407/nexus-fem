#pragma once
#include "nexus/equation/equation_composition.hpp"
#include "nexus/material/local_property_batch.hpp"
namespace Nexus {
class Field;
// A finite physical property family supplies one response and its scalar laws.
// This binding owns source selection, snapshot resources and execution lowering.
class BoundScalarFamily : public std::enable_shared_from_this<BoundScalarFamily> {
  public:
    BoundScalarFamily(const KernelConfig &, const ContributionContext &, std::string input,
                      double default_value,
                      std::shared_ptr<const LocalResponse>,
                      std::vector<std::shared_ptr<ScalarMaterialResponse>>);
    void attach(EquationPiece &);
    void append(EquationPiece &, std::string name, std::string test, std::string trial,
                NumericalTerm, int property, double scale = 1.);
    std::pair<double, double> bounds() const;
    double uniformValue() const {
        return uniform_;
    }
    std::uint64_t projections() const {
        return batch_ ? batch_->projections() : 0;
    }
    std::function<void(double, double)> validate_range;

  private:
    const mfem::GridFunction *source() const;
    void capture();
    KernelConfig config_;
    FieldRegistry &fields_;
    RuntimeContext &runtime_;
    Field *field_ = nullptr;
    StateLevel level_ = StateLevel::Snapshot;
    double uniform_;
    std::shared_ptr<LocalPropertyBatch> batch_;
    std::shared_ptr<const LocalResponse> response_;
    std::vector<std::shared_ptr<ScalarMaterialResponse>> materials_;
    std::vector<DependencyDescriptor> dependencies_;
};
} // namespace Nexus
