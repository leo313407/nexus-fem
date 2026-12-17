#pragma once

#include "nexus/coefficient/scalar_coefficient.hpp"

#include <memory>
#include <string>
#include <vector>

namespace Nexus {

class TableScalarCoefficient final : public ScalarCoefficient {
public:
    TableScalarCoefficient(std::string file, std::vector<std::string> axes,
                           std::string interpolation, std::string extrapolation,
                           std::vector<const mfem::GridFunction*> fields,
                           std::vector<int> field_axis_indices, int dimension,
                           std::vector<std::vector<double>> inline_axes = {},
                           std::vector<double> inline_values = {});
    ~TableScalarCoefficient() override;

    CoefficientExecutionKind executionKind() const noexcept override {
        return CoefficientExecutionKind::DeviceEvaluated;
    }
    mfem::Coefficient& coefficient() override;
    bool usesQuadratureData() const override { return true; }
    void setTime(double time) override;
    void update(const CoefficientUpdateContext& context) override;
    std::uint64_t projectionCount() const noexcept;

private:
    class Adapter;
    std::unique_ptr<Adapter> coefficient_;
};

} // namespace Nexus
