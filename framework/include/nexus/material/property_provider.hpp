#pragma once

#include "nexus/material/material_definition.hpp"
#include "nexus/material/material_descriptor.hpp"
#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>
namespace Nexus {
class ScalarMaterialResponse;
class PropertyProvider {
public:
    virtual ~PropertyProvider() = default;
    virtual std::shared_ptr<PropertyProvider> clone() const = 0;
    virtual std::string name() const = 0;
    virtual std::string version() const { return "1"; }
    virtual std::vector<StateDependency> dependencies() const { return {}; }
    bool dependsOn(StateKey key) const { for (const auto& d : dependencies()) if (d.key == key) return true; return false; }
    virtual bool supportsProperty(PropertyKey, const std::string&) const { return true; }
    virtual bool supports(PropertyExecution execution) const = 0;
    virtual bool supportsStaging(HostStagingPoint point) const { return point == HostStagingPoint::Setup || point == HostStagingPoint::AcceptedStep; }
    virtual std::string dataHash() const { return name() + "@" + version(); }
    virtual void validateBinding(const PropertyBinding&) const {}
    // DeviceNative requires this response. Host-only/staged value providers may omit it.
    virtual std::shared_ptr<ScalarMaterialResponse> scalarResponse(const PropertyBinding&) const { return {}; }
    virtual double evaluate(double state_value, const PropertyBinding& binding) const = 0;
    virtual double evaluate(const std::map<StateKey, double>& states, const PropertyBinding& binding) const { return evaluate(states.empty() ? 0.0 : states.begin()->second, binding); }
};
} // namespace Nexus
