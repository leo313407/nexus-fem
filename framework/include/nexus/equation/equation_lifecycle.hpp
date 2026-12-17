#pragma once
#include "nexus/time/step_data.hpp"
#include "nexus/time/transient_system.hpp"
#include <algorithm>
namespace Nexus {
class RuntimeContext;
// Physical state and diagnostics hooks. Numerical time integration, operator
// compilation, solves and history ownership remain in the platform.
class EquationLifecycle {
  public:
    virtual ~EquationLifecycle() = default;
    virtual void invalidateObservations() {}
    virtual bool requiresStepData() const {
        return true;
    } // conservative default: physical state may require step decomposition
    virtual bool memberScoped() const { return false; }
    virtual std::unique_ptr<StateSnapshot> checkpointState() { return {}; }
    virtual void setup(const TimeState &) {}
    virtual bool begin(const TimeState &) { return true; }
    virtual bool prepare(const TimeState &) { return true; }
    virtual void before(const TimeState &) {}
    virtual void after(const TimeState &, const TransientStepData &) {}
    virtual void accept(const TimeState &) {}
    virtual void commit(const TimeState &) {}
    virtual void resetTrial(const TimeState &) {}
    virtual void reject(const TimeState &) {}
    virtual void rollback(const TimeState &) {}
    virtual void save(const std::filesystem::path &) const {}
    virtual void load(const std::filesystem::path &, const TimeState &) {}
    virtual std::map<std::string, std::string> checkpointMetadata() const { return {}; }
    // Current identity is scoped to actual material uses. A lifecycle may
    // separate immutable identity from its mutable checkpoint metadata.
    virtual std::map<std::string, std::string> checkpointIdentity() const {
        return checkpointMetadata();
    }
};
// Only lifecycles declaring the scoped-data and restore-point contract can be grouped.
class CompositeEquationLifecycle final : public EquationLifecycle {
  public:
    explicit CompositeEquationLifecycle(RuntimeContext &runtime) : runtime_(&runtime) {}
    void add(std::string, std::shared_ptr<EquationLifecycle>, std::vector<std::string> fields = {},
             bool equation_view = false);
    bool memberScoped() const override {
        return runtime_ != nullptr &&
               std::all_of(entries_.begin(), entries_.end(),
                           [](const auto &e) { return e.lifecycle->memberScoped(); });
    }
    bool requiresStepData() const override;
    void invalidateObservations() override;
    std::unique_ptr<StateSnapshot> checkpointState() override;
    void setup(const TimeState &) override;
    bool begin(const TimeState &) override;
    bool prepare(const TimeState &) override;
    void before(const TimeState &) override;
    void after(const TimeState &, const TransientStepData &) override;
    void accept(const TimeState &) override;
    void commit(const TimeState &) override;
    void resetTrial(const TimeState &) override;
    void reject(const TimeState &) override;
    void rollback(const TimeState &) override;
    void save(const std::filesystem::path &) const override;
    void load(const std::filesystem::path &, const TimeState &) override;
    std::map<std::string, std::string> checkpointMetadata() const override;
    std::map<std::string, std::string> checkpointIdentity() const override;

  private:
    struct Entry {
        std::string name;
        std::shared_ptr<EquationLifecycle> lifecycle;
        std::vector<std::string> fields;
        bool equation_view = false;
    };
    void each(const std::function<void(const Entry &)> &, bool reverse = false) const;
    RuntimeContext *runtime_ = nullptr;
    std::vector<Entry> entries_;
};
} // namespace Nexus
