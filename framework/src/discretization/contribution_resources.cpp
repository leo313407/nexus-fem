#include "nexus/equation/equation_composition.hpp"
#include "nexus/registry/component_registry.hpp"
#include <iomanip>
#include <sstream>
namespace Nexus {
SystemConfig sharedContributionConfig(const KernelConfig &k, const ContributionContext &c,
                                      const std::string &field) {
    SystemConfig config = c.system;
    config.parameters.clear();
    config.equation.fields = {field};
    if (!k.material_map.empty())
        config.material_map = k.material_map;
    if (!k.material_state.empty())
        config.material_state = k.material_state;
    const auto group = c.components.contributionDescriptor(k.type).resource_group;
    ComponentParameters merged;
    auto collect = [&](const KernelConfig &item) {
        if (c.components.contributionDescriptor(item.type).resource_group != group)
            return;
        bool selected = item.test_field == field || item.fields == std::vector<std::string>{field};
        for (const auto &port : c.components.contributionDescriptor(item.type).ports) {
            const auto bound = item.bindings.find(port.quantity.name);
            if (port.role == "output" && bound != item.bindings.end())
                selected = selected || bound->second.field == field;
        }
        if (!selected)
            return;
        if (!item.material_map.empty() && item.material_map != config.material_map)
            throw std::runtime_error("Conflicting shared resource material maps");
        if (!item.material_state.empty() &&
            bindingIdentity(item.material_state) != bindingIdentity(config.material_state))
            throw std::runtime_error("Conflicting shared resource state bindings");
        for (const auto &value : item.parameters) {
            auto found = merged.find(value.first);
            if (found != merged.end() && found->second != value.second)
                throw std::runtime_error("Conflicting shared resource parameter: " + value.first);
            merged[value.first] = value.second;
        }
    };
    if (group.empty())
        merged = k.parameters;
    else {
        const auto &equation = c.equation ? *c.equation : c.system.equation;
        for (const auto &item : equation.kernels)
            collect(item);
        for (const auto &item : equation.observables)
            collect(item);
    }
    config.parameters = std::move(merged);
    return config;
}
} // namespace Nexus
