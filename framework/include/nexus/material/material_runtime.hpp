#pragma once
#include "nexus/config/case_config.hpp"
#include "nexus/material/material_catalog.hpp"
#include "nexus/material/material_property_cache.hpp"
#include "nexus/material/material_region_map.hpp"
#include "nexus/material/material_state_store.hpp"
#include "nexus/material/property_provider_registry.hpp"
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
namespace Nexus {
class MaterialRuntime {
public:
    std::unique_ptr<StateSnapshot> checkpointState() {auto tx=std::make_unique<StateTransaction>();tx->add("states",states.checkpointState());tx->add("properties",property_cache.checkpointState());return tx;}
    PropertyProviderRegistry providers;
    MaterialCatalog catalog{&providers.descriptors};
    MaterialPropertyCache property_cache;
    void registerModel(std::string name, MaterialDefinition defaults = {}) {
        if (!models_.emplace(std::move(name), std::move(defaults)).second) throw std::runtime_error("Duplicate material model registration");
    }
    std::map<std::string, std::unique_ptr<RegionMaterialMap>> maps;
    MaterialStateStore states{&providers.descriptors};
    void initialize(const CaseConfig&, const std::map<std::string, std::unique_ptr<mfem::Mesh>>&, MPI_Comm comm = MPI_COMM_WORLD);
    const RegionMaterialMap& map(const std::string& name) const;
    void restoreGeneration() { states.restoreGeneration(); }
    std::string fingerprint() const; // Legacy V1-V4 whole registry identity.
    std::string propertyIdentity(const std::string& map, PropertyKey) const;
    std::map<std::string, std::string> checkpointMetadata() const;
private:
    // Empty catalog container for explicitly registered analytic properties.
    std::map<std::string, MaterialDefinition> models_{{"analytic", {}}};
};
} // namespace Nexus
