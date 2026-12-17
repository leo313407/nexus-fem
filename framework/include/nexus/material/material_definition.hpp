#pragma once

#include "nexus/material/material_key.hpp"
#include "nexus/material/material_unit.hpp"
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace Nexus {
struct PropertyBinding {
    PropertyKey key;
    Unit unit;
    ProviderRef provider;
    std::map<std::string, double> parameters;
    std::map<std::string, std::string> string_parameters;
    std::map<std::string, Unit> parameter_units;
    std::optional<NumericRange> valid_range;
    std::optional<PropertyExecution> preferred_execution;
    std::optional<HostStagingPoint> host_staging;
};
struct ComponentFraction { std::string name; double fraction = 0.0; };
struct CompositionSpec {
    enum class Basis { MassFraction, AtomFraction, MoleFraction };
    Basis basis = Basis::MassFraction;
    std::vector<ComponentFraction> components;
    std::string source;
};
struct MaterialDefinition {
    std::string id;
    std::string name;
    std::string model;
    std::string phase = "solid";
    std::vector<std::string> allowed_phases{"solid"};
    std::optional<CompositionSpec> reference_composition;
    std::map<std::string, std::string> metadata;
    std::map<PropertyKey, PropertyBinding> properties;
    std::uint64_t revision = 1;
};
} // namespace Nexus
