#pragma once

#include "nexus/material/material_key.hpp"
#include "nexus/material/material_unit.hpp"
#include <map>
#include <set>
#include <string>

namespace Nexus {
struct StateDependency { StateKey key; Unit unit; };
struct PropertyDescriptor {
    PropertyKey key; Unit unit; int rank = 0;
    std::set<std::string> phases{"solid"};
    bool strictly_positive = false;
    std::string description;
};
struct StateDescriptor {
    StateKey key; Unit unit; int rank = 0;
    std::set<std::string> sources{"field", "uniform", "quadrature", "coupling"};
};
class MaterialDescriptors {
public:
    bool contains(PropertyKey key) const { return properties_.count(key)!=0; }
    void add(PropertyDescriptor descriptor);
    void add(StateDescriptor descriptor);
    const PropertyDescriptor& property(PropertyKey key) const;
    const StateDescriptor& state(StateKey key) const;
private:
    std::map<PropertyKey, PropertyDescriptor> properties_;
    std::map<StateKey, StateDescriptor> states_;
};
} // namespace Nexus
