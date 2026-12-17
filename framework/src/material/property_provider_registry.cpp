#include "nexus/material/property_provider_registry.hpp"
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

void PropertyProviderRegistry::add(std::shared_ptr<PropertyProvider> provider)
{
    if (!provider || provider->name().empty()) throw std::runtime_error("Invalid material property provider");
    const auto key = provider->name() + "@" + provider->version();
    const auto found = providers_.find(key);
    if (found != providers_.end()) {
        if (found->second->dataHash() != provider->dataHash()) {
            throw std::runtime_error("Conflicting material property provider registration: " + key);
        }
        return;
    }
    providers_.emplace(key, std::move(provider));
}

std::string PropertyProviderRegistry::fingerprint() const
{
    std::ostringstream output;
    output << "providers-v1|";
    for (const auto& [key, provider] : providers_) {
        output << key << '|' << provider->dataHash() << '\n';
    }
    return detail::hashText(output.str());
}

std::shared_ptr<PropertyProvider> PropertyProviderRegistry::resolve(const ProviderRef& ref) const
{
    std::shared_ptr<PropertyProvider> resolved;
    for (const auto& [key, provider] : providers_) {
        const auto full = provider->name();
        const auto dot = full.find('.');
        const auto library = dot == std::string::npos ? std::string() : full.substr(0, dot);
        const auto short_name = dot == std::string::npos ? full : full.substr(dot + 1);
        if ((!ref.library.empty() && ref.library != library) ||
            (ref.provider != full && ref.provider != short_name) ||
            (!ref.version.empty() && ref.version != provider->version())) continue;
        if (resolved) throw std::runtime_error("Ambiguous material property provider: " + ref.provider);
        resolved = provider;
    }
    if (!resolved) throw std::runtime_error("Unknown material property provider or library mismatch: " + ref.provider + "@" + ref.version);
    return resolved;

}

} // namespace Nexus
