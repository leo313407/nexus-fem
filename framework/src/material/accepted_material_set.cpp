#include "nexus/material/accepted_material_set.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/equation/equation_composition.hpp"
#include <cmath>
#include <sstream>
#include <iomanip>
namespace Nexus {
AcceptedMaterialSet::AcceptedMaterialSet(const SystemConfig& config,Field& field,FieldRegistry& fields,
    CouplingGraph& coupling,MaterialRuntime& material,RuntimeContext& runtime,bool partial)
 :config_(config),field_(field),fields_(fields),coupling_(coupling),material_(material),runtime_(runtime),partial_(partial) {
    states_.setDescriptors(material.providers.descriptors);
    for(const auto& item:config.material_state)validateBinding({item.first,1},item.second);
    if(material.map(config.material_map).size()!=static_cast<std::size_t>(field.space().GetNE()))
        throw std::runtime_error("Material map mesh does not match field");
}
bool AcceptedMaterialSet::contains(PropertyKey key) const {
    bool any=false,all=true;
    for(const auto& name:material_.map(config_.material_map).materialNames()) {
        const bool found=material_.catalog.get(name).properties.count(key);any|=found;all&=found;
    }
    const bool global_any=!runtime_.allTrue(!any);
    if(global_any&&!runtime_.allTrue(all))throw std::runtime_error("Material is missing required property "+key.name);
    return global_any;
}
void AcceptedMaterialSet::validateBinding(StateKey key,const MaterialStateConfig& binding) const {
    const auto& descriptor=material_.providers.descriptors.state(key);
    if(canonicalUnit(binding.unit)!=descriptor.unit.text)throw std::runtime_error("Material state "+key.name+" requires SI unit "+descriptor.unit.text);
    if(binding.component!=0)throw std::runtime_error("Scalar material state requires component zero");
    if(binding.time_level!="accepted"||(!binding.refresh.empty()&&binding.refresh!="accepted"))
        throw std::runtime_error("Material requires accepted "+key.name+" state in "+descriptor.unit.text);
    if(binding.value) {if(!std::isfinite(*binding.value))throw std::runtime_error("Nonfinite material state");}
    else if(!binding.coupling.empty()) {(void)coupling_.buffer(binding.coupling,config_.name,binding.source);}
    else {
        if(binding.source!=binding.field)throw std::runtime_error("Material state field source mismatch");
        validateQuantity({key.name,"",descriptor.unit.text,"Accepted material input"},binding.field,fields_);
    }
}
void AcceptedMaterialSet::bind(const StateDependency& dependency) {
    if(bindings_.count(dependency.key))return;
    const auto found=config_.material_state.find(dependency.key.name);
    if(found==config_.material_state.end())throw std::runtime_error("Material requires accepted state "+dependency.key.name);
    const auto& binding=found->second;
    const auto& descriptor=material_.providers.descriptors.state(dependency.key);
    if(binding.value)states_.bindUniform(dependency.key,*binding.value,"configured-uniform",descriptor.unit);
    else if(!binding.coupling.empty()) {
        auto& buffer=coupling_.buffer(binding.coupling,config_.name,binding.source);
        for(const auto& edge:coupling_.edges())if(edge.target_buffer.get()==&buffer)
            validateQuantity({dependency.key.name,"",descriptor.unit.text,"Accepted material input"},edge.source_field,fields_);
        auto state=std::make_unique<mfem::GridFunction>(buffer.FESpace());*state=buffer;
        states_.bindField(dependency.key,*state,"coupling:"+binding.coupling+":"+binding.source,descriptor.unit);
        transfers_[dependency.key]=std::move(state);
    } else {
        if(binding.source!=binding.field)throw std::runtime_error("Material state field source mismatch");
        validateQuantity({dependency.key.name,"",descriptor.unit.text,"Accepted material input"},binding.field,fields_);
        auto view=std::make_unique<FieldStateView>(fields_.get(binding.field),StateLevel::Accepted);
        states_.bindField(dependency.key,view->values(),binding.field,descriptor.unit);
        views_[dependency.key]=std::move(view);
    }
    bindings_[dependency.key]=binding;
}
std::shared_ptr<MaterialPropertyCoefficient> AcceptedMaterialSet::acquire(PropertyKey key) {
    if(auto found=properties_.find(key);found!=properties_.end())return found->second;
    if(sealed_)throw std::runtime_error("Cannot add a material property after setup");
    const auto& map=material_.map(config_.material_map);
    // Region maps contain rank-local materials. Discover the global dependency
    // union before constructing FieldStateView: its true-DOF prolongation is
    // collective, including ranks whose local material is constant.
    std::set<StateKey> required;
    std::string error;
    try {
        for (const auto& name : map.materialNames()) {
            const auto& props = material_.catalog.get(name).properties;
            const auto found = props.find(key);
            if (found == props.end())
                throw std::runtime_error("Material " + name + " is missing required property " + key.name);
            for (const auto& dep : material_.providers.resolve(found->second.provider)->dependencies()) {
                if (dep.key.version != 1 || !config_.material_state.count(dep.key.name))
                    throw std::runtime_error("Material requires accepted state " + dep.key.name);
                required.insert(dep.key);
            }
        }
    } catch (const std::exception& e) { error = e.what(); }
    if (!runtime_.allTrue(error.empty()))
        throw std::runtime_error("Collective material dependency validation failed: " +
            (error.empty() ? "failure on another rank" : error));
    for (const auto& [name, binding] : config_.material_state) {
        const StateKey state{name, 1};
        if (!runtime_.allTrue(required.count(state) == 0))
            bind({state, material_.providers.descriptors.state(state).unit});
    }
    PropertyRequest request;request.partial_assembly=partial_;
    auto property=material_.property_cache.acquire(field_.space(),material_.catalog,material_.providers,map,&states_,key,&runtime_,request);
    properties_[key]=property;return property;
}
void AcceptedMaterialSet::capture(bool initialization) {
    for(auto& [key,view]:views_) {
        if(initialization&&bindings_.at(key).field==field_.descriptor().name)view->initializeFromCurrent();
        else view->capture();
        const auto& source=fields_.get(bindings_.at(key).field);
        const auto version=std::make_pair(source.acceptedRevision(),source.acceptedRollbackEpoch());
        if(!initialization&&source_versions_[key]!=version)states_.publish(key);
        source_versions_[key]=version;
    }
    if(transfers_.empty())return;
    coupling_.applyIncoming(config_.name,fields_,"per_step");
    for(auto& [key,state]:transfers_) {
        const auto& binding=bindings_.at(key);auto& buffer=coupling_.buffer(binding.coupling,config_.name,binding.source);
        const CouplingEdge* selected=nullptr;
        for(const auto& edge:coupling_.edges())if(edge.target_buffer.get()==&buffer)selected=&edge;
        if(!selected)throw std::runtime_error("Accepted material transfer has no declared edge");
        *state=coupling_.stateBuffer(*selected,StateLevel::Accepted);
        const auto& source=fields_.get(selected->source_field);
        const auto version=std::make_pair(source.acceptedRevision(),source.acceptedRollbackEpoch());
        if(!initialization&&source_versions_[key]!=version)states_.publish(key);
        source_versions_[key]=version;
    }
}
void AcceptedMaterialSet::publish() { for(const auto& [key,binding]:bindings_)states_.publish(key); }
void AcceptedMaterialSet::prepareAll(bool force, bool collective) {
    std::string error;
    try {for(auto& [key,property]:properties_)property->prepare(force);}catch(const std::exception& e){error=e.what();}
    if (collective) {
        if (!runtime_.allTrue(error.empty()))
            throw std::runtime_error("Collective material initialization failed: " +
                (error.empty() ? "failure on another rank" : error));
    } else if (!error.empty()) {
        // TimeDriver aggregates prepare failures after all members return.
        // Preserve the failing rank instead of reporting an error on every rank.
        throw std::runtime_error(error);
    }
}
void AcceptedMaterialSet::initialize() {sealed_=true;capture(true);publish();prepareAll(true);}
void AcceptedMaterialSet::prepare() {
    // The caller's whole-step restore point covers capture as well as partial commits.
    capture(false);states_.beginPending();pending_=true;
    try {for(auto& [key,property]:properties_)property->beginPending();prepareAll(false, false);}
    catch(...) {rollback();throw;}
}
void AcceptedMaterialSet::commit() {
    if(!pending_)return;publish();
    for(auto& [key,property]:properties_)property->commitPending();
    states_.commitPending();pending_=false;
}
void AcceptedMaterialSet::rollback() {
    if(!pending_)return;
    for(auto& [key,property]:properties_)property->rollbackPending();
    states_.rollbackPending();pending_=false;
}
void AcceptedMaterialSet::rebuild(std::uint64_t generation) {
    capture(true);states_.restoreGeneration(generation);
    for(auto& [key,property]:properties_)property->invalidate();prepareAll(true);
}
std::unique_ptr<StateSnapshot> AcceptedMaterialSet::checkpointState() {
    auto tx=std::make_unique<StateTransaction>();const bool pending=pending_;const auto sources=source_versions_;
    tx->add("pending",stateSnapshot([this,pending,sources]{pending_=pending;source_versions_=sources;}));
    tx->add("states",states_.checkpointState());
    for(auto& [key,view]:views_)tx->add("accepted_field",view->checkpointState());
    for(auto& [key,state]:transfers_) {auto* target=state.get();mfem::Vector saved(*target);tx->add("transfer",stateSnapshot([target,saved]{*target=saved;}));}
    for(auto& [key,property]:properties_)tx->add("property",property->checkpointState());
    return tx;
}
std::map<std::string,std::string> AcceptedMaterialSet::checkpointIdentity() const {
    std::map<std::string,std::string> result;
    for(const auto& [key,property]:properties_) {
        const auto prefix="property."+key.name+"@"+std::to_string(key.version);
        result[prefix]=material_.propertyIdentity(config_.material_map,key);
        result[prefix+".execution"]=toString(property->execution());
        result[prefix+".staging"]=toString(property->stagingPoint());
    }
    std::map<std::string,MaterialStateConfig> used;
    for(const auto& [key,binding]:bindings_) {
        used.emplace(key.name,binding);
        std::ostringstream source;source<<std::setprecision(17);
        if(binding.value)source<<"uniform:"<<*binding.value;
        else if(!binding.coupling.empty())source<<"coupling:"<<binding.coupling<<":"<<binding.source;
        else source<<binding.field;
        result["state_source."+key.name]=source.str();
        result["state_unit."+key.name]=binding.unit;
        result["state_time_level."+key.name]=binding.time_level;
    }
    result["bindings"]=bindingIdentity(used);
    result["material_map"]=config_.material_map;
    result["state_generation"]=std::to_string(states_.generation());
    return result;
}
std::vector<DependencyDescriptor> AcceptedMaterialSet::dependencies() const {
    std::vector<DependencyDescriptor> result;
    for(const auto& [key,binding]:bindings_)if(!binding.field.empty()) {
        DependencyDescriptor d;d.target_system=config_.name;d.source_field=binding.field;d.input=key.name;
        d.origin="material";d.level=StateLevel::Accepted;result.push_back(d);
    }
    return result;
}
}
