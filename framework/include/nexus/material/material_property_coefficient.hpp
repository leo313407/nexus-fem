#pragma once
#include "mfem.hpp"
#include "nexus/state/state_transaction.hpp"
#include "nexus/equation/dependency.hpp"
#include "nexus/material/material_catalog.hpp"
#include "nexus/material/property_request.hpp"
#include "nexus/material/material_region_map.hpp"
#include "nexus/material/material_state_store.hpp"
#include "nexus/material/property_provider_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cstdint>
#include <map>
#include <memory>
#include <string>
namespace Nexus {
class MaterialPropertyCoefficient {
public:
    std::unique_ptr<StateSnapshot> checkpointState();
    MaterialPropertyCoefficient(mfem::FiniteElementSpace&, const MaterialCatalog&, const PropertyProviderRegistry&, const RegionMaterialMap&, MaterialStateStore*, PropertyKey, const RuntimeContext* = nullptr, PropertyRequest = {});
    mfem::Coefficient& coefficient() { return coefficient_; }
    const mfem::QuadratureFunction& data() const { return data_; }
    mfem::QuadratureFunction& data() { return data_; }
    void prepare(bool force = false);
    void prepareImpl(bool force);
    void beginPending(); void commitPending(); void rollbackPending(); void invalidate();
    const MaterialMetrics& metrics() const { return metrics_; }
    std::uint64_t dataRevision() const { return data_revision_; }
    const mfem::FiniteElementSpace& targetSpace() const { return target_space_; }
    std::vector<DependencyDescriptor> dependencyDescriptors() const;
    std::string cacheIdentity() const { return cache_identity_; }
    PropertyExecution execution() const { return execution_; }
    HostStagingPoint stagingPoint() const { return staging_point_; }
private:
    std::size_t projectScalarResponses(const std::map<std::string,std::shared_ptr<ScalarMaterialResponse>>& responses);
    mfem::FiniteElementSpace& target_space_;
    const MaterialCatalog& catalog_;
    const PropertyProviderRegistry& providers_;
    const RegionMaterialMap& region_map_;
    MaterialStateStore* states_;
    PropertyKey key_;
    const RuntimeContext* runtime_;
    std::unique_ptr<mfem::IntegrationRule> owned_rule_;
    PropertyRequest request_;
    long space_sequence_;
    std::unique_ptr<mfem::QuadratureSpace> qspace_;
    mfem::QuadratureFunction data_;
    mfem::QuadratureFunctionCoefficient coefficient_;
    std::map<std::string, std::shared_ptr<ScalarMaterialResponse>> native_responses_;
    std::string device_parameter_identity_;
    std::map<std::string, std::shared_ptr<PropertyProvider>> binding_providers_;
    MaterialMetrics metrics_;
    std::string cache_identity_;
    PropertyExecution execution_ = PropertyExecution::HostOnly;
    HostStagingPoint staging_point_ = HostStagingPoint::AcceptedStep;
    std::uint64_t data_revision_ = 0;
    bool prepared_ = false;
    std::unique_ptr<mfem::QuadratureFunction> pending_data_backup_;
    std::string pending_cache_identity_;
    PropertyExecution pending_execution_ = PropertyExecution::HostOnly;
    HostStagingPoint pending_staging_point_ = HostStagingPoint::AcceptedStep;
    bool pending_prepared_ = false;
    bool pending_active_ = false;
};
} // namespace Nexus
