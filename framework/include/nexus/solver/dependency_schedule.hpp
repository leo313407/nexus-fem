#pragma once
#include "nexus/config/case_config.hpp"
#include "nexus/equation/dependency.hpp"
#include <functional>
#include <ostream>
#include <vector>
namespace Nexus {
class LinearSystem;
class RuntimeContext;
class FixedPointControl;
struct ScheduleNode {
    std::string name;
    std::vector<std::string> members;
    bool opaque_feedback = false;
};
struct ScheduleBlock {
    std::vector<std::size_t> nodes;
    bool cyclic = false;
};
// Built from declarations, before numerical plans are compiled. Indices refer
// to the compiled participants, never to contribution or field enumeration.
struct DependencySchedule {
    std::vector<ScheduleNode> nodes;
    std::vector<ScheduleBlock> blocks;
    std::vector<std::pair<std::size_t,std::size_t>> edges;
    static DependencySchedule build(std::vector<ScheduleNode>, const std::vector<DependencyDescriptor>&);
    bool hasCycle() const;
    std::string scheme(const std::string& requested) const;
    void write(std::ostream&) const;
};
struct ScheduleResult {
    int iterations = 0;
    double update = 0, defect = 0;
    bool has_residual_monitor = false;
    double residual_l2 = 0, initial_residual_l2 = 0, normalized_residual_l2 = 0;
};
using ScheduleBefore = std::function<void(const std::string&, const std::string&)>;
using ScheduleSolve = std::function<bool(LinearSystem&, int)>;
using ScheduleObserve = std::function<void(std::size_t, int, const FixedPointControl&, double)>;
bool executeSchedule(RuntimeContext&, const CouplingConfig&, const std::vector<LinearSystem*>&,
                     const DependencySchedule&, const ScheduleBefore&, const ScheduleSolve&,
                     ScheduleResult&, const ScheduleObserve& = {});
} // namespace Nexus
