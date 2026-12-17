#pragma once
#include "nexus/material/property_provider.hpp"
#include <map>
namespace Nexus {
class PropertyProviderRegistry {
public:
    MaterialDescriptors descriptors;
    void add(std::shared_ptr<PropertyProvider> provider);
    std::shared_ptr<PropertyProvider> resolve(const ProviderRef& ref) const;
    std::string fingerprint() const;
private:
    std::map<std::string, std::shared_ptr<PropertyProvider>> providers_;
};
} // namespace Nexus
