#pragma once
#include <string>
#include <vector>
#include <ostream>
namespace Nexus {
enum class StateLevel { Current, Snapshot, Accepted, History };
enum class EvaluationChannel { Value, Gradient, Divergence, NormalValue };
// Metadata for scheduling and future analytic material chain rules. This is
// independent of nonlinear_pairs (which only selects the solve mode).
enum class DerivativeCapability { Unspecified, Analytic, Unavailable };
struct DependencyDescriptor {
    std::string source_system, target_system, source_field, target_field;
    std::string input, origin, term;
    StateLevel level = StateLevel::Current;
    std::string refresh = "snapshot";
    EvaluationChannel channel = EvaluationChannel::Value;
    int component = 0;
    std::string provider_identity;
    std::string phase = "solve"; // solve, initialization, observation
    DerivativeCapability derivative = DerivativeCapability::Unspecified;
    bool require_current_owner = false;
    std::string transfer_identity;
};
inline const char* stateLevelName(StateLevel level) {
    switch(level){case StateLevel::Current:return "current";case StateLevel::Snapshot:return "snapshot";
        case StateLevel::Accepted:return "accepted";case StateLevel::History:return "history";}return "invalid";
}
StateLevel dependencyStateLevel(const std::string&);
struct FieldRead;
struct MaterialStateConfig;
// Direct FE reads have one supported capture boundary per state layer. History
// belongs to the time integrator, not an unindexed user input port.
void validateDirectFieldRead(const FieldRead&);
void validateDirectBinding(const MaterialStateConfig&);
void writeDependencies(std::ostream&, const std::vector<DependencyDescriptor>&);
}
