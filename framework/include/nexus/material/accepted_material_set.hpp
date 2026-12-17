#pragma once
#include "nexus/config/case_config.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/material/material.hpp"
namespace Nexus {
class Field;
class FieldRegistry;
class CouplingGraph;
class RuntimeContext;
// Accepted-only projection and transaction service. It owns no equation or physical law.
// acquire() binds only dependencies of the requested properties; all acquisition precedes setup.
class AcceptedMaterialSet {
  public:
    AcceptedMaterialSet(const SystemConfig &, Field &, FieldRegistry &, CouplingGraph &,
                        MaterialRuntime &, RuntimeContext &, bool partial);
    std::shared_ptr<MaterialPropertyCoefficient> acquire(PropertyKey);
    bool contains(PropertyKey) const;
    const auto &acquired() const {
        return properties_;
    }
    void initialize();
    void prepare();
    void commit();
    void rollback();
    void rebuild(std::uint64_t generation);
    std::unique_ptr<StateSnapshot> checkpointState();
    MaterialStateStore &states() {
        return states_;
    }
    const MaterialStateStore &states() const {
        return states_;
    }
    bool pending() const {
        return pending_;
    }
    std::vector<DependencyDescriptor> dependencies() const;
    std::map<std::string, std::string> checkpointIdentity() const;

  private:
    void validateBinding(StateKey, const MaterialStateConfig &) const;
    void bind(const StateDependency &);
    void capture(bool initialization);
    void publish();
    void prepareAll(bool force, bool collective = true);
    SystemConfig config_;
    Field &field_;
    FieldRegistry &fields_;
    CouplingGraph &coupling_;
    MaterialRuntime &material_;
    RuntimeContext &runtime_;
    bool partial_;
    bool pending_ = false, sealed_ = false;
    MaterialStateStore states_;
    std::map<StateKey, std::unique_ptr<FieldStateView>> views_;
    std::map<StateKey, std::unique_ptr<mfem::GridFunction>> transfers_;
    std::map<StateKey, MaterialStateConfig> bindings_;
    std::map<StateKey, std::pair<std::uint64_t, std::uint64_t>> source_versions_;
    std::map<PropertyKey, std::shared_ptr<MaterialPropertyCoefficient>> properties_;
};
} // namespace Nexus
