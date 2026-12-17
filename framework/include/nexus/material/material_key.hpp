#pragma once

#include <string>
#include <tuple>

namespace Nexus {

struct PropertyKey {
    std::string name;
    int version = 1;
    bool operator<(const PropertyKey& other) const { return std::tie(name, version) < std::tie(other.name, other.version); }
    bool operator==(const PropertyKey& other) const { return name == other.name && version == other.version; }
};
struct StateKey {
    std::string name;
    int version = 1;
    bool operator<(const StateKey& other) const { return std::tie(name, version) < std::tie(other.name, other.version); }
    bool operator==(const StateKey& other) const { return name == other.name && version == other.version; }
};
struct NumericRange { double minimum = 0.0; double maximum = 0.0; };
struct ProviderRef { std::string library; std::string provider; std::string version; };

} // namespace Nexus
