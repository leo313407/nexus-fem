#pragma once

#include "mfem.hpp"
#include "nexus/state/state_transaction.hpp"
#include "nexus/material/material_descriptor.hpp"
#include "nexus/material/material_state.hpp"
#include <cstdint>
#include <map>
#include <string>

namespace Nexus {
class MaterialStateStore {
public:
    std::unique_ptr<StateSnapshot> checkpointState();
    explicit MaterialStateStore(const MaterialDescriptors* descriptors = nullptr) : descriptors_(descriptors) {}
    void setDescriptors(const MaterialDescriptors& descriptors);
    using ScalarState = MaterialState;
    void bindField(StateKey key, const mfem::GridFunction& field, std::string source_id, Unit unit, StateTimeLevel level = StateTimeLevel::Accepted);
    void bindUniform(StateKey key, double value, std::string source_id, Unit unit, StateTimeLevel level = StateTimeLevel::Accepted);
    void bindQuadrature(StateKey key, const mfem::QuadratureFunction& values, std::string source_id, Unit unit, StateTimeLevel level = StateTimeLevel::Accepted, bool coupling = false);
    void project(StateKey key, mfem::QuadratureFunction& target) const;
    void publish(StateKey key);
    void beginPending();
    void commitPending();
    void rollbackPending();
    void restoreGeneration(std::uint64_t previous = 0);
    bool has(StateKey key) const;
    const ScalarState& scalar(StateKey key) const;
    DependencySignature signature(StateKey key) const;
    std::uint64_t generation() const { return generation_; }
private:
    void bind(StateKey key, ScalarState state);
    const MaterialDescriptors* descriptors_;
    std::map<StateKey, ScalarState> states_;
    std::uint64_t generation_ = 1;
    std::map<StateKey, std::pair<std::uint64_t, std::uint64_t>> pending_revisions_;
    bool pending_ = false;
};
} // namespace Nexus
