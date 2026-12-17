#include "nexus/system/block_linear_system.hpp"

#include "nexus/registry/component_registry.hpp"

namespace Nexus {

BlockLinearSystem::BlockLinearSystem(SystemConfig config, FieldRegistry& registry,
                                     RuntimeContext& runtime, ComponentRegistry& components)
    : config_(std::move(config)),
      fields_([&]() {
          std::vector<Field*> result;
          for (const auto& name : config_.equation.fields) { result.push_back(&registry.get(name)); }
          return result;
      }()),
      runtime_(runtime), layout_(fields_), components_(components),
      graph_(config_, fields_, layout_, components_)
{
    actual_assembly_ = config_.assembly == "auto"
        ? (runtime_.usesDevice() ? "partial" : "full") : config_.assembly;
}

} // namespace Nexus
