#include "nexus/material/material_descriptor.hpp"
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

void MaterialDescriptors::add(PropertyDescriptor d)
{
    if (d.key.name.empty() || d.key.version <= 0 || d.unit.text.empty() || d.rank != 0 || d.phases.empty())
        throw std::runtime_error("Invalid scalar property descriptor");
    d.unit.text = canonicalUnit(d.unit.text);
    auto it = properties_.find(d.key);
    if (it != properties_.end()) {
        const auto& old = it->second;
        if (!(old.unit == d.unit) || old.rank != d.rank || old.phases != d.phases || old.strictly_positive != d.strictly_positive)
            throw std::runtime_error("Conflicting property descriptor: " + d.key.name);
        return;
    }
    properties_.emplace(d.key, std::move(d));
}
void MaterialDescriptors::add(StateDescriptor d)
{
    if (d.key.name.empty() || d.key.version <= 0 || d.unit.text.empty() || d.rank != 0 || d.sources.empty())
        throw std::runtime_error("Invalid scalar state descriptor");
    d.unit.text = canonicalUnit(d.unit.text);
    auto it = states_.find(d.key);
    if (it != states_.end()) {
        if (!(it->second.unit == d.unit) || it->second.rank != d.rank || it->second.sources != d.sources)
            throw std::runtime_error("Conflicting state descriptor: " + d.key.name);
        return;
    }
    states_.emplace(d.key, std::move(d));
}
const PropertyDescriptor& MaterialDescriptors::property(PropertyKey key) const
{
    auto it = properties_.find(key);
    if (it == properties_.end()) throw std::runtime_error("Unknown material property descriptor: " + key.name);
    return it->second;
}
const StateDescriptor& MaterialDescriptors::state(StateKey key) const
{
    auto it = states_.find(key);
    if (it == states_.end()) throw std::runtime_error("Unknown material state descriptor: " + key.name);
    return it->second;
}

} // namespace Nexus
