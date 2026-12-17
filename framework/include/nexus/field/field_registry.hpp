#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "mfem.hpp"
#include "nexus/state/state_transaction.hpp"
#include "nexus/equation/dependency.hpp"

#include <map>
#include <cstdint>
#include <memory>
#include <string>

namespace Nexus {
class FieldRegistry;

class FieldView {
public:
    mfem::FiniteElementSpace& space() const;
    mfem::GridFunction& solution() const;
    std::size_t generation() const { return generation_; }

private:
    struct State;
    FieldView(std::weak_ptr<State> state, std::size_t generation)
        : state_(std::move(state)), generation_(generation) {}
    std::shared_ptr<State> validate() const;
    std::weak_ptr<State> state_;
    std::size_t generation_ = 0;
    friend class Field;
};

class Field {
public:
    Field(FieldConfig config, mfem::Mesh& mesh);
    ~Field();

    const FieldConfig& descriptor() const { return config_; }
    mfem::FiniteElementSpace& space() { validateExternal(); return *space_; }
    const mfem::FiniteElementSpace& space() const { validateExternal(); return *space_; }
    mfem::GridFunction& solution() { validateExternal(); return *solution_; }
    const mfem::GridFunction& solution() const { validateExternal(); return *solution_; }
    bool isParallel() const { return parallel_; }
    bool isView() const { return external_; }
    void bindExternal(mfem::GridFunction& solution, const std::shared_ptr<void>& owner);
    void bindTrialView(mfem::GridFunction& solution,const std::shared_ptr<void>& owner);
    FieldView view() const;
    std::size_t externalGeneration() const { return external_generation_; }
    mfem::ParFiniteElementSpace& parSpace() const;
    mfem::ParGridFunction& parSolution() const;
    struct AcceptedState { mfem::Vector values; std::uint64_t generation=0; const Field* owner=nullptr; long space_sequence=-1,mesh_sequence=-1; };
    const mfem::Vector& acceptedTrueDofs() const;
    std::uint64_t acceptedRevision() const { return accepted_revision_; }
    std::uint64_t acceptedRollbackEpoch() const { return accepted_rollback_epoch_; }
    AcceptedState checkpointAccepted() const;
    std::unique_ptr<StateSnapshot> checkpointState();
    void restoreAccepted(const AcceptedState&);
    void acceptTrueDofs(const mfem::Vector&);
    void acceptCurrent(); // explicit initialization after external rebinding

private:
    void validateExternal() const;
    FieldConfig config_;
    std::unique_ptr<mfem::FiniteElementCollection> collection_;
    std::unique_ptr<mfem::FiniteElementSpace> owned_space_;
    std::unique_ptr<mfem::GridFunction> owned_solution_;
    mfem::FiniteElementSpace* space_ = nullptr;
    mfem::GridFunction* solution_ = nullptr;
    bool parallel_ = false;
    bool external_ = false;
    std::weak_ptr<void> external_owner_;
    std::size_t external_generation_ = 0;
    std::shared_ptr<FieldView::State> view_state_;
    mfem::Vector accepted_values_;
    bool accepted_valid_=false;
    std::uint64_t accepted_generation_=0, accepted_revision_=0, accepted_rollback_epoch_=0;
    long accepted_space_sequence_=-1, accepted_mesh_sequence_=-1;
    int accepted_holds_=0;
    void publishAcceptedCurrent();
    friend class AcceptedFieldScope;
};

// Controls publication only: does not implement a multi-member transaction.
// Existing workflow acceptance points call publish(); subsolves cannot advance
// the accepted backing store while this scope is active.
class AcceptedFieldScope {
public:
    explicit AcceptedFieldScope(FieldRegistry&);
    explicit AcceptedFieldScope(std::vector<Field*>);
    ~AcceptedFieldScope();
    void publish();
    AcceptedFieldScope(const AcceptedFieldScope&)=delete;
    AcceptedFieldScope& operator=(const AcceptedFieldScope&)=delete;
private:std::vector<Field*> fields_;
};

class FieldRegistry {
public:
    void create(const FieldConfig& config, MeshRegistry& meshes);
    Field& get(const std::string& name) const;
    const std::map<std::string, std::unique_ptr<Field>>& entries() const { return fields_; }

private:
    std::map<std::string, std::unique_ptr<Field>> fields_;
};

// A stored input plane, independent of the live trial vector. capture() always
// uses the requested level; initialization is an explicit workflow operation.
class FieldStateView {
public:
    FieldStateView(Field&,StateLevel);
    void capture();
    void initializeFromCurrent();
    mfem::GridFunction& values(){return *values_;}
    std::unique_ptr<StateSnapshot> checkpointState();
private:
    Field& field_;StateLevel level_;std::unique_ptr<mfem::GridFunction> values_;
    void validate()const;
};

} // namespace Nexus
