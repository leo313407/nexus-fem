#include "nexus/runtime/performance.hpp"
#include "nexus/material/material_state_store.hpp"
#include "nexus/material/material_internal.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <mpi.h>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace Nexus {
std::unique_ptr<StateSnapshot> MaterialStateStore::checkpointState() {
    PerformanceScope measured("state.material_store.capture");
    const auto states=states_;const auto generation=generation_;const auto pending=pending_;const auto revisions=pending_revisions_;
    return stateSnapshot([this,states,generation,pending,revisions]{states_=states;generation_=generation;pending_=pending;pending_revisions_=revisions;});
}


void MaterialStateStore::setDescriptors(const MaterialDescriptors& d)
{
    if (!states_.empty() && descriptors_ != &d) throw std::runtime_error("Cannot replace descriptors of a bound state store");
    descriptors_ = &d;
}
void MaterialStateStore::bind(StateKey key, ScalarState state)
{
    if (!descriptors_) throw std::runtime_error("Material state descriptors are not registered");
    const auto& descriptor = descriptors_->state(key);
    state.unit.text = canonicalUnit(state.unit.text);
    if (!(state.unit == descriptor.unit)) throw std::runtime_error("State binding has invalid SI unit for " + key.name);
    if (state.source_id.empty() || !descriptor.sources.count(state.source_kind)) throw std::runtime_error("Missing or unsupported material state source: " + key.name);
    if (pending_) throw std::runtime_error("Cannot rebind a material state during a pending transaction");
    auto found = states_.find(key);
    if (found != states_.end()) {
        const auto& old = found->second;
        if (old.field == state.field && old.quadrature == state.quadrature && old.uniform == state.uniform &&
            old.source_id == state.source_id && old.source_kind == state.source_kind && old.unit == state.unit && old.time_level == state.time_level) return;
        ++generation_;
    }
    state.generation = generation_;
    states_[key] = std::move(state);
}
void MaterialStateStore::bindField(StateKey key, const mfem::GridFunction& field,
                                   std::string source_id, Unit unit, StateTimeLevel level)
{
    if (field.FESpace()->GetVDim() != 1) throw std::runtime_error("Material state field must be scalar");
    ScalarState s; s.field = &field; s.source_id = std::move(source_id); s.unit = std::move(unit); s.time_level = level;
    bind(key, std::move(s));
}
void MaterialStateStore::bindUniform(StateKey key, double value, std::string source_id, Unit unit, StateTimeLevel level)
{
    if (!std::isfinite(value)) throw std::runtime_error("Non-finite uniform material state");
    ScalarState s; s.uniform = value; s.source_kind = "uniform"; s.source_id = std::move(source_id); s.unit = std::move(unit); s.time_level = level;
    bind(key, std::move(s));
}
void MaterialStateStore::bindQuadrature(StateKey key, const mfem::QuadratureFunction& values,
                                      std::string source_id, Unit unit, StateTimeLevel level, bool coupling)
{
    if (values.GetVDim() != 1) throw std::runtime_error("Material quadrature state must be scalar");
    ScalarState s; s.quadrature = &values; s.source_kind = coupling ? "coupling" : "quadrature";
    s.source_id = std::move(source_id); s.unit = std::move(unit); s.time_level = level;
    bind(key, std::move(s));
}
void MaterialStateStore::project(StateKey key, mfem::QuadratureFunction& target) const
{
    const auto& s = scalar(key);
    if (s.field) {
        if (s.field->FESpace()->GetMesh() != target.GetSpace()->GetMesh()) throw std::runtime_error("Material state field mesh mismatch");
        if (mfem::Device::Allows(mfem::Backend::CUDA)) {
            const auto* volume = dynamic_cast<const mfem::QuadratureSpace*>(target.GetSpace());
            if (!volume || !s.field->FESpace()->GetQuadratureInterpolator(*volume))
                throw std::runtime_error("DeviceNative state projection has no device quadrature interpolator; host fallback refused");
        }
        target.ProjectGridFunction(*s.field);
    } else if (s.quadrature) {
        // A coupling view is borrowed, same mesh and identical quadrature only; no implicit interpolation.
        const auto& source = *s.quadrature;
        if (source.GetSpace()->GetMesh() != target.GetSpace()->GetMesh() || source.Size() != target.Size())
            throw std::runtime_error("Material quadrature state mesh/layout mismatch");
        for (int e = 0; e < target.GetSpace()->GetMesh()->GetNE(); ++e) {
            const auto& a = source.GetSpace()->GetIntRule(e); const auto& b = target.GetSpace()->GetIntRule(e);
            if (a.GetNPoints() != b.GetNPoints()) throw std::runtime_error("Material quadrature state integration rule mismatch");
            for (int q = 0; q < a.GetNPoints(); ++q)
                if (a[q].x != b[q].x || a[q].y != b[q].y || a[q].z != b[q].z || a[q].weight != b[q].weight)
                    throw std::runtime_error("Material quadrature state integration rule mismatch");
        }
        target = source;
    } else target = s.uniform;
}

void MaterialStateStore::publish(StateKey key)
{
    auto found = states_.find(key);
    if (found == states_.end()) throw std::runtime_error("Cannot publish unknown state: " + key.name);
    ++found->second.revision;
}

void MaterialStateStore::beginPending()
{
    if (pending_) throw std::runtime_error("Material state pending transaction is already active");
    pending_revisions_.clear();
    for (const auto& [key, state] : states_) {
        pending_revisions_.emplace(key, std::make_pair(state.generation, state.revision));
    }
    pending_ = true;
}

void MaterialStateStore::commitPending()
{
    pending_revisions_.clear();
    pending_ = false;
}

void MaterialStateStore::rollbackPending()
{
    if (!pending_) return;
    for (auto& [key, state] : states_) {
        const auto found = pending_revisions_.find(key);
        if (found != pending_revisions_.end()) {
            state.generation = found->second.first;
            state.revision = found->second.second;
        }
    }
    pending_revisions_.clear();
    pending_ = false;
}

void MaterialStateStore::restoreGeneration(std::uint64_t previous)
{
    generation_ = std::max(generation_, previous) + 1;
    for (auto& [key, state] : states_) {
        state.generation = generation_;
        state.revision = 0;
    }
}

bool MaterialStateStore::has(StateKey key) const { return states_.count(key) != 0; }

const MaterialStateStore::ScalarState& MaterialStateStore::scalar(StateKey key) const
{
    const auto found = states_.find(key);
    if (found == states_.end()) {
        throw std::runtime_error("Missing scalar state: " + key.name);
    }
    return found->second;
}

DependencySignature MaterialStateStore::signature(StateKey key) const
{
    const auto& state = scalar(key);
    return {state.source_kind + "/" + state.source_id + "/" + state.unit.text + "/" + toString(state.time_level),
            state.generation, state.revision};
}

} // namespace Nexus
