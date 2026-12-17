#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/linear_algebra/block_layout.hpp"
#include "nexus/linear_algebra/block_operator_graph.hpp"
#include "nexus/system/linear_system.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include <string>
#include <vector>

namespace Nexus {

class ComponentRegistry;

class BlockLinearSystem : public LinearSystem {
public:
    BlockLinearSystem(SystemConfig config, FieldRegistry& fields, RuntimeContext& runtime,
                      ComponentRegistry& components);

    const std::string& name() const override { return config_.name; }
    const std::string& actualAssembly() const override { return actual_assembly_; }
    const std::string& solverType() const override { return config_.solver.type; }
    const std::string& preconditionerType() const override { return actual_preconditioner_; }
    const SolveStatistics& statistics() const override { return statistics_; }
    std::vector<Field*> fields() const override { return fields_; }

protected:
    SystemConfig config_;
    std::vector<Field*> fields_;
    RuntimeContext& runtime_;
    BlockLayout layout_;
    ComponentRegistry& components_;
    BlockOperatorGraph graph_;
    SolveStatistics statistics_;
    std::string actual_assembly_;
    std::string actual_preconditioner_;
};

} // namespace Nexus
