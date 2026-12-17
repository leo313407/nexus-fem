#include "nexus/runtime/performance.hpp"
#include "nexus/field/field_registry.hpp"

#include <stdexcept>

namespace Nexus {

struct FieldView::State {
    mfem::FiniteElementSpace* space = nullptr;
    mfem::GridFunction* solution = nullptr;
    std::weak_ptr<void> owner;
    std::size_t generation = 0;
    bool alive = true;
};

std::shared_ptr<FieldView::State> FieldView::validate() const
{
    auto state = state_.lock();
    if (!state || !state->alive) {
        throw std::runtime_error("Field view owner has been destroyed");
    }
    if (state->generation != generation_) {
        throw std::runtime_error("Field view generation is stale");
    }
    if (state->owner.expired()) {
        throw std::runtime_error("Field view owner token has expired");
    }
    return state;
}

mfem::FiniteElementSpace& FieldView::space() const { return *validate()->space; }
mfem::GridFunction& FieldView::solution() const { return *validate()->solution; }

Field::Field(FieldConfig config, mfem::Mesh& mesh) : config_(std::move(config))
{
    const int dimension = mesh.Dimension();
    if (config_.family == "H1") {
        collection_ = std::make_unique<mfem::H1_FECollection>(config_.order, dimension);
    } else if (config_.family == "L2") {
        collection_ = std::make_unique<mfem::L2_FECollection>(config_.order, dimension);
    } else if (config_.family == "RT") {
        collection_ = std::make_unique<mfem::RT_FECollection>(config_.order, dimension);
    } else {
        throw std::runtime_error("Unsupported finite element family: " + config_.family);
    }
    if (auto* parallel_mesh = dynamic_cast<mfem::ParMesh*>(&mesh)) {
        parallel_ = true;
        owned_space_ = std::make_unique<mfem::ParFiniteElementSpace>(
            parallel_mesh, collection_.get(), config_.components, mfem::Ordering::byNODES);
        owned_solution_ = std::make_unique<mfem::ParGridFunction>(
            static_cast<mfem::ParFiniteElementSpace*>(owned_space_.get()));
    } else {
        owned_space_ = std::make_unique<mfem::FiniteElementSpace>(
            &mesh, collection_.get(), config_.components, mfem::Ordering::byNODES);
        owned_solution_ = std::make_unique<mfem::GridFunction>(owned_space_.get());
    }
    space_ = owned_space_.get();
    solution_ = owned_solution_.get();
    *solution_ = config_.initial_value;
    view_state_ = std::make_shared<FieldView::State>();
    publishAcceptedCurrent();
}

Field::~Field()
{
    view_state_->alive = false;
    ++view_state_->generation;
    view_state_->space = nullptr;
    view_state_->solution = nullptr;
    view_state_->owner.reset();
}

void Field::bindExternal(mfem::GridFunction& solution, const std::shared_ptr<void>& owner)
{
    if (!owner) { throw std::runtime_error("External field requires an owner token: " + config_.name); }
    if (!solution.FESpace()) { throw std::runtime_error("External field has no finite-element space: " + config_.name); }
    if (solution.FESpace()->GetVDim() != config_.components) {
        throw std::runtime_error("External field component mismatch: " + config_.name);
    }
    if (solution.FESpace()->GetMesh() != space_->GetMesh()) {
        throw std::runtime_error("External field mesh mismatch: " + config_.name);
    }
    solution_ = &solution;
    space_ = solution.FESpace();
    parallel_ = dynamic_cast<mfem::ParGridFunction*>(&solution) != nullptr;
    external_ = true;
    external_owner_ = owner;
    ++external_generation_;
    accepted_valid_=false; // never borrow the old owner's accepted state
    view_state_->space = space_;
    view_state_->solution = solution_;
    view_state_->owner = owner;
    view_state_->generation = external_generation_;
}

void Field::bindTrialView(mfem::GridFunction& solution,const std::shared_ptr<void>& owner) {
    validateExternal();auto previous=external_owner_.lock();
    if(!external_||!previous||!owner||previous.owner_before(owner)||owner.owner_before(previous)||solution.FESpace()!=space_)
        throw std::runtime_error("Trial view requires the same live owner and finite-element space: "+config_.name);
    if(solution_==&solution)return;
    const bool accepted=accepted_valid_;bindExternal(solution,owner);
    if(accepted){accepted_valid_=true;accepted_generation_=external_generation_;}
}

FieldView Field::view() const
{
    validateExternal();
    if (!external_) { throw std::runtime_error("Owned field does not expose an external view: " + config_.name); }
    return FieldView(view_state_, external_generation_);
}

void Field::validateExternal() const
{
    if (external_ && external_owner_.expired()) {
        throw std::runtime_error("External field owner has expired: " + config_.name);
    }
}

mfem::ParFiniteElementSpace& Field::parSpace() const
{
    validateExternal();
    auto* result = dynamic_cast<mfem::ParFiniteElementSpace*>(space_);
    if (!result) { throw std::runtime_error("Field is not parallel: " + config_.name); }
    return *result;
}

mfem::ParGridFunction& Field::parSolution() const
{
    validateExternal();
    auto* result = dynamic_cast<mfem::ParGridFunction*>(solution_);
    if (!result) { throw std::runtime_error("Field is not parallel: " + config_.name); }
    return *result;
}

void FieldRegistry::create(const FieldConfig& config, MeshRegistry& meshes)
{
    if (fields_.count(config.name)) { throw std::runtime_error("Duplicate field: " + config.name); }
    fields_.emplace(config.name, std::make_unique<Field>(config, meshes.get(config.mesh)));
}

Field& FieldRegistry::get(const std::string& name) const
{
    const auto found = fields_.find(name);
    if (found == fields_.end()) { throw std::runtime_error("Unknown field: " + name); }
    return *found->second;
}

const mfem::Vector& Field::acceptedTrueDofs() const {
    validateExternal();
    if(!accepted_valid_||accepted_generation_!=external_generation_||
       accepted_space_sequence_!=space_->GetSequence()||accepted_mesh_sequence_!=space_->GetMesh()->GetSequence()||
       accepted_values_.Size()!=space_->GetTrueVSize())
        throw std::runtime_error("Accepted source unavailable or stale; explicitly initialize/transfer accepted state for "+config_.name);
    return accepted_values_;
}
void Field::acceptTrueDofs(const mfem::Vector& values) {
    validateExternal();if(accepted_holds_)return;
    if(values.Size()!=space_->GetTrueVSize())throw std::runtime_error("Accepted field layout mismatch: "+config_.name);
    accepted_values_=values;accepted_values_.UseDevice(true);accepted_valid_=true;
    accepted_generation_=external_generation_;accepted_space_sequence_=space_->GetSequence();accepted_mesh_sequence_=space_->GetMesh()->GetSequence();++accepted_revision_;
}
void Field::publishAcceptedCurrent() {
    validateExternal();mfem::Vector values;solution_->GetTrueDofs(values);
    const int hold=accepted_holds_;accepted_holds_=0;try{acceptTrueDofs(values);}catch(...){accepted_holds_=hold;throw;}accepted_holds_=hold;
}
void Field::acceptCurrent(){if(accepted_holds_)throw std::runtime_error("Cannot explicitly initialize Accepted during a held workflow");publishAcceptedCurrent();}
std::unique_ptr<StateSnapshot> Field::checkpointState() {
    PerformanceScope measured("state.field.capture");
    validateExternal();auto* space=space_;const auto sequence=space_->GetSequence(),mesh_sequence=space_->GetMesh()->GetSequence();
    const mfem::Vector current(*solution_),accepted(accepted_values_);const bool valid=accepted_valid_,external=external_;const auto owner=external_owner_.lock();
    return stateSnapshot([this,space,sequence,mesh_sequence,current,accepted,valid,external,owner] {
        validateExternal();
        const auto now=external_owner_.lock();
        if(external_!=external||(external&&(now.owner_before(owner)||owner.owner_before(now))))throw std::runtime_error("Cannot restore transaction across changed external owner: "+config_.name);
        if(space_!=space||space_->GetSequence()!=sequence||space_->GetMesh()->GetSequence()!=mesh_sequence)
            throw std::runtime_error("Cannot restore transaction across changed field space: "+config_.name);
        *solution_=current;accepted_values_=accepted;accepted_valid_=valid;accepted_generation_=external_generation_;
        accepted_space_sequence_=sequence;accepted_mesh_sequence_=mesh_sequence;++accepted_revision_;++accepted_rollback_epoch_;
    });
}
Field::AcceptedState Field::checkpointAccepted()const{return {mfem::Vector(acceptedTrueDofs()),external_generation_,this,space_->GetSequence(),space_->GetMesh()->GetSequence()};}
void Field::restoreAccepted(const AcceptedState& state) {
    if(state.owner!=this)throw std::runtime_error("Accepted checkpoint belongs to a different field");
    if(state.generation!=external_generation_)throw std::runtime_error("Cannot restore Accepted across external field generations");
    if(state.space_sequence!=space_->GetSequence()||state.mesh_sequence!=space_->GetMesh()->GetSequence())throw std::runtime_error("Cannot restore Accepted across changed DOF/mesh layout");
    const int hold=accepted_holds_;accepted_holds_=0;try{acceptTrueDofs(state.values);}catch(...){accepted_holds_=hold;throw;}accepted_holds_=hold;++accepted_rollback_epoch_;
}
AcceptedFieldScope::AcceptedFieldScope(FieldRegistry& fields){for(const auto& f:fields.entries()){fields_.push_back(f.second.get());++f.second->accepted_holds_;}}
AcceptedFieldScope::AcceptedFieldScope(std::vector<Field*> fields){for(auto* f:fields)if(std::find(fields_.begin(),fields_.end(),f)==fields_.end()){fields_.push_back(f);++f->accepted_holds_;}}
AcceptedFieldScope::~AcceptedFieldScope(){for(auto* f:fields_)--f->accepted_holds_;}
void AcceptedFieldScope::publish(){for(auto* f:fields_)f->publishAcceptedCurrent();}

} // namespace Nexus

namespace Nexus {
FieldStateView::FieldStateView(Field& field,StateLevel level):field_(field),level_(level) {
    if(level!=StateLevel::Snapshot&&level!=StateLevel::Accepted)throw std::runtime_error("Stored field input requires Snapshot or Accepted");
    if(field.isParallel())values_=std::make_unique<mfem::ParGridFunction>(&field.parSpace());
    else values_=std::make_unique<mfem::GridFunction>(&field.space());
    capture();
}
void FieldStateView::validate()const {
    if(values_->FESpace()!=&field_.space()||values_->Size()!=field_.solution().Size())throw std::runtime_error("Stored field input layout changed; recompile the equation");
}
void FieldStateView::capture(){validate();if(level_==StateLevel::Accepted)values_->SetFromTrueDofs(field_.acceptedTrueDofs());else *values_=field_.solution();}
void FieldStateView::initializeFromCurrent(){validate();*values_=field_.solution();}
std::unique_ptr<StateSnapshot> FieldStateView::checkpointState(){validate();const mfem::Vector saved(*values_);return stateSnapshot([this,saved]{validate();*values_=saved;});}
}
