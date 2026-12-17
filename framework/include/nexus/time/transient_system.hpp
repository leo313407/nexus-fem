#pragma once

#include "nexus/system/linear_system.hpp"

#include <filesystem>
#include <map>

namespace Nexus {

struct TimeState {
    double time = 0.0;
    double dt = 0.0;
    int step = 0;
    int attempted_steps = 0;
    int accepted_steps = 0;
};

class TransientSystem : public LinearSystem {
public:
    ~TransientSystem() override = default;
    virtual void setupTime(const TimeState& state) = 0;
    // Invoked instead of setupTime when resuming from a V6 checkpoint;
    // skips emitting initial t=0 acceptance/history events before loadState().
    virtual void setupRestart(const TimeState& state) { setupTime(state); }
    virtual void prepareSteadyState(double /*time*/) {
        throw std::runtime_error(
            "solve.initial_state=steady is not supported by transient system " + name());
    }
    virtual bool solveSteadyState(double /*time*/) {
        throw std::runtime_error(
            "solve.initial_state=steady is not supported by transient system " + name());
    }
    virtual bool beginStep(const TimeState& state) = 0;
    // prepareStep is the collective transaction boundary for derived state and
    // staged coefficients.  It runs after all systems have entered a step and
    // before any system advances the trial solution.
    virtual bool prepareStep(const TimeState&) { return true; }
    virtual bool advanceStep(TimeState& state) = 0;
    virtual void acceptStep(const TimeState& state) = 0;
    // commitStep is deliberately separate from acceptStep: acceptStep records
    // the trial field, while commitStep publishes material/state transactions.
    virtual void commitStep(const TimeState&) {}
    virtual void rejectStep(const TimeState& state) = 0;
    // Restart a coupling sweep without aborting the enclosing step transaction.
    virtual void resetTrial(const TimeState& state) { rejectStep(state); }
    virtual void rollbackStep(const TimeState& state) { rejectStep(state); }
    virtual void saveState(const std::filesystem::path& directory) const = 0;
    virtual void loadState(const std::filesystem::path& directory, const TimeState& state) = 0;
    virtual std::map<std::string, std::string> checkpointMetadata() const { return {}; }
    // V5 scopes framework material identity to actual uses. Existing source
    // extensions keep their metadata unchanged unless they opt into this hook.
    virtual std::map<std::string,std::string> checkpointIdentity() const { return checkpointMetadata(); }
    bool solve() final { return false; }
    bool requiresOuterIteration() const override { return false; }
};

} // namespace Nexus
