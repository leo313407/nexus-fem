#include "nexus/Parameters.hpp"
#include <algorithm>
#include <stdexcept>

namespace Nexus {
Parameters& Parameters::real(std::string name, double value,
                             std::string unit, std::string description) {
    if (schema_.definitions().count(name)) throw std::runtime_error("Duplicate parameter: " + name);
    schema_.optional(name, ComponentParameterKind::Scalar, value)
        .describe(name, std::move(description), std::move(unit));
    return *this;
}
Parameters& Parameters::requiredReal(std::string name, std::string unit,
                                     std::string description) {
    if (schema_.definitions().count(name)) throw std::runtime_error("Duplicate parameter: " + name);
    schema_.required(name, ComponentParameterKind::Scalar)
        .describe(name, std::move(description), std::move(unit));
    return *this;
}
Parameters& Parameters::input(std::string name, std::string quantity, std::string unit) {
    if (name.empty() || quantity.empty() || unit.empty())
        throw std::runtime_error("Input needs a name, quantity and unit");
    for (const auto& input : inputs_)
        if (input.name == name) throw std::runtime_error("Duplicate input: " + name);
    for (const auto& material : materials_)
        if (material.name == name) throw std::runtime_error("Duplicate input: " + name);
    gradients_.push_back(false);
    inputs_.push_back({std::move(name), std::move(quantity), std::move(unit),
                       "Named scalar input", {"H1", "L2"}, 1});
    return *this;
}
Parameters& Parameters::material(std::string name, std::string quantity, std::string unit) {
    if (name.empty() || quantity.empty() || unit.empty())
        throw std::runtime_error("Material input needs a name, quantity and unit");
    for (const auto& input : inputs_)
        if (input.name == name) throw std::runtime_error("Duplicate input: " + name);
    for (const auto& input : materials_)
        if (input.name == name) throw std::runtime_error("Duplicate input: " + name);
    materials_.push_back({std::move(name), std::move(quantity), std::move(unit), "Scalar material input"});
    return *this;
}
Parameters& Parameters::property(std::string name, std::string quantity,
                                 std::string unit, bool positive) {
    if (!output_.name.empty()) throw std::runtime_error("Scalar material has one output property");
    if (name.empty() || quantity.empty() || unit.empty())
        throw std::runtime_error("Property needs a name, quantity and unit");
    output_ = {std::move(name), std::move(quantity), std::move(unit), "Scalar property"};
    positive_ = positive;
    return *this;
}
Parameters& Parameters::description(std::string text) {
    description_ = std::move(text);
    return *this;
}
Parameters& Parameters::affine(bool value) { affine_ = value; return *this; }
double Parameters::real(const std::string& name) const {
    const auto values = schema_.resolve(values_);
    return std::get<double>(values.at(name));
}
ScalarInput Parameters::input(const std::string& name) const {
    int offset = 0;
    for (std::size_t i = 0; i < inputs_.size(); ++i) {
        if (inputs_[i].name == name) {
            if (gradients_[i]) throw std::runtime_error("Gradient requires a gradient handle: " + name);
            return {offset};
        }
        offset += gradients_[i] ? dimension_ : 1;
    }
    for (std::size_t i = 0; i < materials_.size(); ++i)
        if (materials_[i].name == name) return {offset + static_cast<int>(i)};
    throw std::runtime_error("Unknown named input: " + name);
}
GradientInput Parameters::gradient(const std::string& name) const {
    int offset = 0;
    for (std::size_t i = 0; i < inputs_.size(); ++i) {
        if (inputs_[i].name == name) {
            if (!gradients_[i]) throw std::runtime_error("Scalar input requires a scalar handle: " + name);
            return {offset, dimension_};
        }
        offset += gradients_[i] ? dimension_ : 1;
    }
    throw std::runtime_error("Unknown gradient input: " + name);
}
int Parameters::inputChannels() const {
    int n = 0;
    for (bool gradient : gradients_) n += gradient ? dimension_ : 1;
    return n;
}
Parameters& Parameters::gradient(std::string name, std::string quantity, std::string unit) {
    input(std::move(name), std::move(quantity), std::move(unit));
    gradients_.back() = true; inputs_.back().families = {"H1"};
    return *this;
}
Parameters& Parameters::range(const std::string& name, double minimum, double maximum) {
    schema_.range(name, minimum, maximum); return *this;
}
Parameters& Parameters::formulaRevision(std::string revision) {
    if (revision.empty() || revision.find_first_of(" \t\r\n|@;") != std::string::npos)
        throw std::runtime_error("Formula revision must be a nonempty token");
    formula_revision_ = std::move(revision); return *this;
}
Parameters& Parameters::phases(std::vector<std::string> phases) {
    if (phases.empty()) throw std::runtime_error("Material must declare at least one phase");
    std::sort(phases.begin(), phases.end());
    if (phases.front().empty() || std::adjacent_find(phases.begin(), phases.end()) != phases.end())
        throw std::runtime_error("Invalid or duplicate material phase");
    phases_ = std::move(phases); return *this;
}
Parameters Parameters::resolved(const ComponentParameters& values, int dimension) const {
    if (dimension < 1 || dimension > 3) throw std::runtime_error("Point formulas support dimensions 1 through 3");
    auto result = *this;
    result.values_ = schema_.resolve(values); result.dimension_ = dimension;
    return result;
}
} // namespace Nexus
