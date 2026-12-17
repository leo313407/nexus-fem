#pragma once
#include "nexus/Point.hpp"
#include "nexus/registry/component_parameter_schema.hpp"
#include "nexus/equation/field_read.hpp"

namespace Nexus {
// One declaration supplies parsing, units, documentation and input layout.
// The resolved object is host-only; formulas retain just scalar values/handles.
class Parameters {
public:
    Parameters& real(std::string name, double default_value,
                     std::string unit, std::string description);
    Parameters& requiredReal(std::string name, std::string unit,
                             std::string description);
    Parameters& input(std::string name, std::string quantity, std::string unit);
    Parameters& gradient(std::string name, std::string quantity, std::string unit);
    Parameters& range(const std::string& name, double minimum, double maximum);
    Parameters& formulaRevision(std::string revision);
    Parameters& phases(std::vector<std::string> phases);
    GradientInput gradient(const std::string& name) const;
    bool isGradient(std::size_t input) const { return gradients_.at(input); }
    int inputChannels() const;
    int dimension() const { return dimension_; }
    const std::string& formulaRevision() const { return formula_revision_; }
    std::string checkpointRevision() const { return formula_revision_; }
    const std::vector<std::string>& phases() const { return phases_; }
    Parameters& material(std::string name, std::string quantity, std::string unit);
    Parameters& property(std::string name, std::string quantity,
                         std::string unit, bool positive = false);
    Parameters& description(std::string text);
    Parameters& affine(bool value = true);
    double real(const std::string& name) const;
    ScalarInput input(const std::string& name) const;

    const ComponentParameterSchema& schema() const { return schema_; }
    const std::vector<QuantityContract>& inputs() const { return inputs_; }
    const std::vector<QuantityContract>& materials() const { return materials_; }
    const QuantityContract& output() const { return output_; }
    const std::string& description() const { return description_; }
    bool positive() const { return positive_; }
    bool isAffine() const { return affine_; }
    Parameters resolved(const ComponentParameters& values, int dimension = 1) const;
private:
    ComponentParameterSchema schema_;
    ComponentParameters values_;
    std::vector<QuantityContract> inputs_, materials_;
    QuantityContract output_;
    std::string description_;
    std::vector<bool> gradients_;
    std::string formula_revision_ = "1";
    std::vector<std::string> phases_{"solid"};
    int dimension_ = 1;
    bool positive_ = false;
    bool affine_ = false;
};
} // namespace Nexus
