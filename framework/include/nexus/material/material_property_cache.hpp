#pragma once
#include "nexus/material/material_property_coefficient.hpp"
#include <cstddef>
#include <map>
namespace Nexus {
class MaterialPropertyCache {
public:
    std::unique_ptr<StateSnapshot> checkpointState();
    std::shared_ptr<MaterialPropertyCoefficient> acquire(mfem::FiniteElementSpace&, const MaterialCatalog&, const PropertyProviderRegistry&, const RegionMaterialMap&, MaterialStateStore*, PropertyKey, const RuntimeContext* = nullptr, PropertyRequest = {});
    std::size_t liveEntries();
    std::vector<std::pair<const mfem::FiniteElementSpace*,DependencyDescriptor>> dependencyDescriptors() const;
private:
    std::map<std::string, std::weak_ptr<MaterialPropertyCoefficient>> entries_;
};
} // namespace Nexus
