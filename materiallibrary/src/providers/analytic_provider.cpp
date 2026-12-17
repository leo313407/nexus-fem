#include "nexus/materiallibrary/providers/analytic_provider.hpp"
#include <cmath>
#include <stdexcept>

namespace Nexus::MaterialLibrary {
namespace {
class QuadraticProvider final : public PropertyProvider {
public:
    using PropertyProvider::evaluate;
    std::shared_ptr<PropertyProvider> clone() const override { return std::make_shared<QuadraticProvider>(*this); }
    std::string name() const override { return "material_library.quadratic"; }
    std::vector<StateDependency> dependencies() const override { return {{{"temperature", 1}, {"K"}}}; }
    bool supports(PropertyExecution execution) const override {
        return execution == PropertyExecution::HostStaged || execution == PropertyExecution::HostOnly;
    }
    bool supportsStaging(HostStagingPoint point) const override { return point == HostStagingPoint::AcceptedStep; }
    void validateBinding(const PropertyBinding& binding) const override {
        for (const auto* name : {"a0", "a1", "a2", "reference_temperature"}) {
            const auto it = binding.parameters.find(name);
            if (it == binding.parameters.end() || !std::isfinite(it->second))
                throw std::runtime_error("material_library.quadratic requires finite parameter: " + std::string(name));
        }
    }
    double evaluate(double temperature, const PropertyBinding& binding) const override {
        const double x = temperature - binding.parameters.at("reference_temperature");
        const double value = binding.parameters.at("a0") + binding.parameters.at("a1") * x + binding.parameters.at("a2") * x * x;
        if (!std::isfinite(value)) throw std::runtime_error("quadratic provider returned non-finite value");
        return value;
    }
};
}
std::shared_ptr<PropertyProvider> quadraticProvider() { return std::make_shared<QuadraticProvider>(); }
}
