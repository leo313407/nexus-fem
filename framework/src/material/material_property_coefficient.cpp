#include "nexus/material/material_property_coefficient.hpp"
#include "nexus/material/material_internal.hpp"
#include "nexus/material/scalar_material_response.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <mpi.h>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace Nexus {
std::unique_ptr<StateSnapshot> MaterialPropertyCoefficient::checkpointState() {
    const mfem::Vector data(data_);const auto identity=cache_identity_;const auto execution=execution_;const auto staging=staging_point_;const bool prepared=prepared_;
    const bool pending=pending_active_,pending_prepared=pending_prepared_;const auto pending_identity=pending_cache_identity_;const auto pending_execution=pending_execution_;const auto pending_staging=pending_staging_point_;
    auto backup=std::make_shared<mfem::Vector>();if(pending_data_backup_)*backup=*pending_data_backup_;
    return stateSnapshot([this,data,identity,execution,staging,prepared,pending,pending_prepared,pending_identity,pending_execution,pending_staging,backup]{
        if(data.Size()!=data_.Size())throw std::runtime_error("Material layout changed during transaction");
        data_=data;cache_identity_=identity;execution_=execution;staging_point_=staging;prepared_=prepared;++data_revision_;device_parameter_identity_.clear();
        pending_active_=pending;pending_prepared_=pending_prepared;pending_cache_identity_=pending_identity;pending_execution_=pending_execution;pending_staging_point_=pending_staging;
        pending_data_backup_.reset();if(pending){pending_data_backup_=std::make_unique<mfem::QuadratureFunction>(*qspace_);*pending_data_backup_=*backup;}
    });
}


MaterialPropertyCoefficient::MaterialPropertyCoefficient(
    mfem::FiniteElementSpace& target_space, const MaterialCatalog& catalog,
    const PropertyProviderRegistry& providers, const RegionMaterialMap& region_map,
    MaterialStateStore* states, PropertyKey key, const RuntimeContext* runtime, PropertyRequest request)
    : target_space_(target_space), catalog_(catalog), providers_(providers), region_map_(region_map),
      states_(states), key_(std::move(key)), runtime_(runtime),
      owned_rule_(request.integration_rule ? std::make_unique<mfem::IntegrationRule>(*request.integration_rule) : nullptr),
      request_([&] { request.integration_rule = owned_rule_.get(); return request; }()), space_sequence_(target_space.GetSequence()),
      qspace_(detail::consumerQuadrature(target_space, request_)),
      data_(*qspace_), coefficient_(data_)
{
    // A coefficient may enter a pending transaction before its first prepare.
    // Keep that rollback state deterministic instead of preserving the
    // intentionally uninitialized QuadratureFunction storage from MFEM.
    data_ = 0.0;
    if (region_map_.mesh() != target_space.GetMesh() ||
        region_map_.size() != static_cast<std::size_t>(target_space.GetMesh()->GetNE())) {
        throw std::runtime_error("Material map and FE mesh mismatch");
    }
}

void MaterialPropertyCoefficient::invalidate() { prepared_ = false; }

void MaterialPropertyCoefficient::beginPending()
{
    if (pending_active_) throw std::runtime_error("Material property pending transaction is already active");
    pending_data_backup_ = std::make_unique<mfem::QuadratureFunction>(*qspace_);
    *pending_data_backup_ = data_;
    pending_cache_identity_ = cache_identity_;
    pending_execution_ = execution_;
    pending_staging_point_ = staging_point_;
    pending_prepared_ = prepared_;
    pending_active_ = true;
}

std::vector<DependencyDescriptor> MaterialPropertyCoefficient::dependencyDescriptors() const {
    std::vector<DependencyDescriptor> out;
    for(const auto& name:region_map_.materialNames()) {
        const auto& binding=catalog_.get(name).properties.at(key_);auto provider=providers_.resolve(binding.provider);
        for(const auto& dep:provider->dependencies()) {
            DependencyDescriptor read;read.input=dep.key.name;read.origin="material";read.term=key_.name+"@"+std::to_string(key_.version);
            read.provider_identity=provider->dataHash();
            read.derivative=DerivativeCapability::Unspecified;
            if(states_&&states_->has(dep.key)) {
                const auto& state=states_->scalar(dep.key);read.level=state.time_level==StateTimeLevel::Accepted?StateLevel::Accepted:
                    state.time_level==StateTimeLevel::CurrentNonlinear?StateLevel::Current:StateLevel::Snapshot;

                if(state.source_kind=="field"&&state.source_id.rfind("coupling:",0)!=0)read.source_field=state.source_id;
            } else read.level=StateLevel::Accepted;
            read.refresh=read.level==StateLevel::Accepted?"accepted_step":"snapshot";out.push_back(std::move(read));
        }
    }return out;
}

void MaterialPropertyCoefficient::commitPending()
{
    pending_data_backup_.reset();
    pending_active_ = false;
}

void MaterialPropertyCoefficient::rollbackPending()
{
    if (!pending_active_) return;
    data_ = *pending_data_backup_;++data_revision_;
    cache_identity_ = pending_cache_identity_;
    execution_ = pending_execution_;
    staging_point_ = pending_staging_point_;
    prepared_ = pending_prepared_;
    pending_data_backup_.reset();
    pending_active_ = false;
}

void MaterialPropertyCoefficient::prepare(bool force)
{
    try { prepareImpl(force); }
    catch (...) { prepared_ = false; data_ = 0.0; throw; }
}
void MaterialPropertyCoefficient::prepareImpl(bool force)
{
    if (region_map_.meshSequence() != target_space_.GetMesh()->GetSequence())
        throw std::runtime_error("Material map mesh generation changed; rebuild map and property handle");
    if (space_sequence_ != target_space_.GetSequence()) {
        if (pending_active_) throw std::runtime_error("Cannot change material space generation during pending transaction");
        qspace_ = detail::consumerQuadrature(target_space_, request_);
        data_.SetSpace(qspace_.get());
        space_sequence_ = target_space_.GetSequence();
        prepared_ = false;
    }
    std::ostringstream static_identity;
    static_identity << "qdata-v4|" << catalog_.fingerprint() << '|' << region_map_.fingerprint()
             << "|property=" << key_.name << ':' << key_.version
             << "|ne=" << target_space_.GetMesh()->GetNE()
             << "|space_generation=" << target_space_.GetSequence()
             << "|geometry_generation=" << target_space_.GetMesh()->GetNodesSequence();
    if (target_space_.GetMesh()->GetNE()) {
        const auto& rule = qspace_->GetIntRule(0);
        static_identity << "|qrule=" << rule.GetOrder() << ":" << rule.GetNPoints();
        for (int q = 0; q < rule.GetNPoints(); ++q)
            static_identity << std::setprecision(17) << ":" << rule[q].x << ":" << rule[q].y << ":" << rule[q].z << ":" << rule[q].weight;
    }

    bool has_host_staged = false;
    bool has_device_native = false;
    bool has_host_only = false;
    for (const auto& material_name : region_map_.materialNames()) {
        const auto& material = catalog_.get(material_name);
        const auto found = material.properties.find(key_);
        if (found == material.properties.end()) {
            throw std::runtime_error("Material " + material_name + " does not define property " + key_.name);
        }
        auto& provider = binding_providers_[material_name];
        if (!provider) provider = providers_.resolve(found->second.provider)->clone();
        provider->validateBinding(found->second);
        if (!provider->supportsProperty(key_, material.phase)) throw std::runtime_error("Provider does not support requested property/phase");
        detail::addBindingIdentity(static_identity, found->second, *provider);
        PropertyExecution resolved = found->second.preferred_execution.value_or(
            provider->supports(PropertyExecution::DeviceNative) ? PropertyExecution::DeviceNative :
            provider->supports(PropertyExecution::HostStaged) ? PropertyExecution::HostStaged : PropertyExecution::HostOnly);
        if (found->second.host_staging && resolved != PropertyExecution::HostStaged)
            throw std::runtime_error("Staging is only valid for HostStaged properties");
        if (!provider->supports(resolved)) {
            throw std::runtime_error("Provider " + provider->name() + " does not support " + toString(resolved));
        }
        if (((runtime_ && runtime_->usesDevice()) || request_.partial_assembly) && resolved == PropertyExecution::HostOnly) {
            throw std::runtime_error("HostOnly material property is not valid on a device path");
        }
        const auto staging = found->second.host_staging.value_or(provider->dependencies().empty() ? HostStagingPoint::Setup : HostStagingPoint::AcceptedStep);
        if (resolved == PropertyExecution::HostStaged && !provider->supportsStaging(staging)) {
            throw std::runtime_error("Provider " + provider->name() + " does not support requested staging point");
        }
        has_host_staged = has_host_staged || resolved == PropertyExecution::HostStaged;
        has_device_native = has_device_native || resolved == PropertyExecution::DeviceNative;
        has_host_only = has_host_only || resolved == PropertyExecution::HostOnly;
        if (resolved == PropertyExecution::HostStaged) staging_point_ = staging;
        for (const auto& dependency : provider->dependencies()) {
            const auto candidate = dependency.key;
            if (!states_) throw std::runtime_error("State-dependent property requires a state store");
            const auto& state = states_->scalar(candidate);
            const auto& descriptor = providers_.descriptors.state(candidate);
            if (canonicalUnit(dependency.unit.text) != descriptor.unit.text || state.unit.text != descriptor.unit.text)
                throw std::runtime_error("Provider state dependency unit mismatch");
            if (state.field && state.field->FESpace()->GetMesh() != target_space_.GetMesh())
                throw std::runtime_error("Material state field mesh mismatch");
            if (state.time_level != StateTimeLevel::Accepted) {
                throw std::runtime_error("Only accepted material state is enabled for this request");
            }
            // The state signature is appended to the qdata identity below,
            // after all binding validation has selected the execution path.
        }
    }
    // A single qdata can contain batches with different provider capabilities.
    // Keep the strongest aggregate label for diagnostics; the binding-level
    // checks above remain authoritative and prevent an illegal fallback.
    if (has_host_staged) execution_ = PropertyExecution::HostStaged;
    else if (has_device_native) execution_ = PropertyExecution::DeviceNative;
    else if (has_host_only) execution_ = PropertyExecution::HostOnly;
    const auto next_parameter_identity = detail::hashText(static_identity.str());
    std::ostringstream identity;
    identity << static_identity.str();
    // State revisions are deliberately appended only to the qdata identity.
    // The formula/parameter buffers below retain their device copy across a
    // state-only refresh; this is the key distinction between local GPU
    // evaluation and repeatedly rebuilding the coefficient on the host.
    for (const auto& material_name : region_map_.materialNames()) {
        const auto& material = catalog_.get(material_name);
        const auto found = material.properties.find(key_);
        auto& provider = binding_providers_[material_name];
        if (!provider) provider = providers_.resolve(found->second.provider)->clone();
        for (const auto& dependency : provider->dependencies()) {
            const auto candidate = dependency.key;
            const auto signature = states_->signature(candidate);
            identity << "|state=" << signature.value << ':' << signature.generation << ':' << signature.revision;
        }
    }
    const auto next_identity = detail::hashText(identity.str());
    if (prepared_ && !force && next_identity == cache_identity_) {
        ++metrics_.qdata_cache_hits;
        return;
    }

    if (data_.Size() == 0) {
        cache_identity_ = next_identity;
        prepared_ = true;++data_revision_;
        ++metrics_.qdata_cache_misses;
        return;
    }
    data_ = 0.0;
    std::size_t points = 0;
    const auto resolvedExecution = [&](const std::string& name) {
        const auto& b = catalog_.get(name).properties.at(key_); const auto& p = binding_providers_.at(name);
        return b.preferred_execution.value_or(p->supports(PropertyExecution::DeviceNative) ? PropertyExecution::DeviceNative :
            p->supports(PropertyExecution::HostStaged) ? PropertyExecution::HostStaged : PropertyExecution::HostOnly);
    };
    // Formula selection belongs to the provider. All native material values
    // share the response used by analytic JVPs; no platform formula switch.
    if (device_parameter_identity_ != next_parameter_identity) {
        native_responses_.clear();
        for (const auto& name : region_map_.materialNames()) {
            if (resolvedExecution(name) != PropertyExecution::DeviceNative) continue;
            auto response = binding_providers_.at(name)->scalarResponse(catalog_.get(name).properties.at(key_));
            if (!response) throw std::runtime_error("DeviceNative provider requires a scalar response: " + name);
            native_responses_.emplace(name, std::move(response));
        }
        device_parameter_identity_ = next_parameter_identity;
        if (!native_responses_.empty()) ++metrics_.device_parameter_uploads;
    }
    const bool thermal_property = catalog_.descriptors().property(key_).strictly_positive;
    points += projectScalarResponses(native_responses_);
    if (has_host_staged || has_host_only) {
        // HostStaged and HostOnly retain a single host batch path.  HostStaged
        // is invoked only at the lifecycle boundary selected by the binding;
        // consumers never call provider->evaluate during assembly.
        // HostOnly/HostStaged providers write through the explicit host view.
        // The qfunction is normally device-enabled, so GetValues() alone would
        // create a host alias without making the host copy the current write
        // location after the preceding device initialization.  HostWrite()
        // establishes the correct host->device transition boundary; the PA
        // consumer will move the completed batch to device when it reads it.
        std::map<StateKey, std::unique_ptr<mfem::QuadratureFunction>> projected_states;
        for (const auto& material_name : region_map_.materialNames()) {
            const auto dependencies = binding_providers_.at(material_name)->dependencies();
            for (const auto& dependency : dependencies) {
                if (!projected_states.count(dependency.key))
                    projected_states.emplace(dependency.key, std::make_unique<mfem::QuadratureFunction>(*qspace_));
            }
        }
        for (auto& [key, values] : projected_states) {
            if (!states_) throw std::runtime_error("State-dependent property requires a state store");
            states_->project(key, *values);
            ++metrics_.state_projection_count;
        }
        mfem::Vector host_batch(data_.Size()); host_batch.UseDevice(true);
        double* host_data = host_batch.HostWrite();
        std::fill(host_data, host_data + data_.Size(), 0.0);
        for (int element = 0; element < target_space_.GetMesh()->GetNE(); ++element) {
            const int slot = region_map_.slotForElement(element);
            const auto& material = catalog_.get(region_map_.materialNames().at(static_cast<std::size_t>(slot)));
            const auto& binding = material.properties.at(key_);
            if (resolvedExecution(material.name) == PropertyExecution::DeviceNative) continue;
            const auto provider = binding_providers_.at(material.name);
            const auto& integration_rule = qspace_->GetIntRule(element);
            const int offset = qspace_->Offset(element);
            for (int q = 0; q < integration_rule.GetNPoints(); ++q) {
                std::map<StateKey, double> state_values;
                for (const auto& dependency : provider->dependencies())
                    state_values.emplace(dependency.key, projected_states.at(dependency.key)->HostRead()[offset + q]);
                const double value = provider->evaluate(state_values, binding);
                if (!std::isfinite(value)) throw std::runtime_error("Material provider returned non-finite value");
                if (value <= 0.0 && thermal_property) {
                    throw std::runtime_error("Thermal material property must be positive");
                }
                host_data[offset + q] = value;
                ++points;
            }
        }
        if (has_device_native) {
            const double* staged_values = host_batch.Read(true);
            mfem::Array<int> host_points;
            for(int e=0;e<target_space_.GetNE();++e) {
                const auto& name=region_map_.materialNames()[region_map_.slotForElement(e)];
                if(resolvedExecution(name)==PropertyExecution::DeviceNative)continue;
                for(int q=0;q<qspace_->GetIntRule(e).GetNPoints();++q)host_points.Append(qspace_->Offset(e)+q);
            }
            const int* indices=host_points.Read();double* output=data_.ReadWrite(true);
            mfem::forall(host_points.Size(),[=] MFEM_HOST_DEVICE(int i){output[indices[i]]=staged_values[indices[i]];});
        } else { data_ = host_batch; }
    }
    for (const auto& material_name : region_map_.materialNames()) {
        const auto& binding = catalog_.get(material_name).properties.at(key_);
        if (!binding.valid_range) continue;
        const double lo = binding.valid_range->minimum, hi = binding.valid_range->maximum;
        // Validate only this material's elements. Reduction downloads one scalar.
        for (int e = 0; e < target_space_.GetMesh()->GetNE(); ++e) {
            if (region_map_.materialNames()[region_map_.slotForElement(e)] != material_name) continue;
            mfem::Vector view; data_.GetValues(e, view);
            if (view.Min() < lo || view.Max() > hi) throw std::runtime_error("Material output outside binding valid_range");
        }
    }
    cache_identity_ = next_identity;
    prepared_ = true;++data_revision_;
    ++metrics_.qdata_cache_misses;
    ++metrics_.property_batch_evaluations;
    metrics_.property_evaluated_points += points;
    if (execution_ == PropertyExecution::HostStaged) ++metrics_.host_staging_count;
    metrics_.qdata_bytes_current = data_.Size() * sizeof(double);
    metrics_.qdata_bytes_peak = std::max(metrics_.qdata_bytes_peak, metrics_.qdata_bytes_current);
}

} // namespace Nexus
