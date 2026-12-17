#include "nexus/materiallibrary/providers/provider_registry.hpp"
#include <cmath>
#include <stdexcept>
namespace Nexus::MaterialLibrary {
namespace {
class StagedConstant final : public PropertyProvider {
public:
    using PropertyProvider::evaluate;
    std::shared_ptr<PropertyProvider> clone() const override { return std::make_shared<StagedConstant>(*this); }
    std::string name() const override { return "material_library.staged_constant"; }
    bool supports(PropertyExecution execution) const override { return execution == PropertyExecution::HostStaged; }
    bool supportsStaging(HostStagingPoint point) const override { return point == HostStagingPoint::Setup; }
    void validateBinding(const PropertyBinding& binding) const override {
        if (!binding.parameters.count("value") || !std::isfinite(binding.parameters.at("value")))
            throw std::runtime_error("staged constant requires a finite value");
        const auto unit = binding.parameter_units.find("value");
        if (unit != binding.parameter_units.end() && canonicalUnit(unit->second.text) != canonicalUnit(binding.unit.text))
            throw std::runtime_error("constant parameter unit does not match property unit");
    }
    double evaluate(double, const PropertyBinding& binding) const override { return binding.parameters.at("value"); }
};

}
std::shared_ptr<PropertyProvider> stagedConstantProvider(){return std::make_shared<StagedConstant>();}
}
