#include "nexus/runtime/performance.hpp"
#include "nexus/material/material_property_cache.hpp"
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

std::vector<std::pair<const mfem::FiniteElementSpace*,DependencyDescriptor>> MaterialPropertyCache::dependencyDescriptors() const {
    std::vector<std::pair<const mfem::FiniteElementSpace*,DependencyDescriptor>> out;
    for(const auto& entry:entries_)if(auto handle=entry.second.lock())
        for(auto read:handle->dependencyDescriptors())out.push_back({&handle->targetSpace(),std::move(read)});
    return out;
}

std::unique_ptr<StateSnapshot> MaterialPropertyCache::checkpointState() {
    PerformanceScope measured("state.property_cache.capture");
    auto tx=std::make_unique<StateTransaction>();const auto entries=entries_;tx->add("membership",stateSnapshot([this,entries]{entries_=entries;}));
    for(const auto& e:entries_)if(auto p=e.second.lock()){auto point=std::shared_ptr<StateSnapshot>(p->checkpointState());tx->add(e.first,stateSnapshot([p,point]{point->restore();}));}return tx;
}
std::size_t MaterialPropertyCache::liveEntries()
{
    for (auto it = entries_.begin(); it != entries_.end();) {
        if (it->second.expired()) it = entries_.erase(it); else ++it;
    }
    return entries_.size();
}
std::shared_ptr<MaterialPropertyCoefficient> MaterialPropertyCache::acquire(
    mfem::FiniteElementSpace& space, const MaterialCatalog& catalog,
    const PropertyProviderRegistry& providers, const RegionMaterialMap& map,
    MaterialStateStore* states, PropertyKey key, const RuntimeContext* runtime, PropertyRequest request)
{
    liveEntries();
    std::ostringstream id;
    id << &space << ':' << &catalog << ':' << &providers << ':' << &map << ':' << states << ':' << runtime
       << ':' << key.name << ':' << key.version << ':' << request.rank << ':' << request.location
       << ':' << static_cast<int>(request.time_level) << ':' << request.partial_assembly;
    if (request.integration_rule) {
        id << ":ir:" << request.integration_rule->GetNPoints() << ':' << request.integration_rule->GetOrder();
        for (int i=0;i<request.integration_rule->GetNPoints();++i) {
            const auto& p=request.integration_rule->IntPoint(i);
            id << std::setprecision(17) << ':' << p.x << ':' << p.y << ':' << p.z << ':' << p.weight;
        }
    }
    auto& entry = entries_[id.str()];
    if (auto handle = entry.lock()) return handle;
    auto handle = std::make_shared<MaterialPropertyCoefficient>(space, catalog, providers, map, states, key, runtime, request);
    entry = handle;
    return handle;
}

} // namespace Nexus
