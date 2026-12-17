#include "nexus/material/material_catalog.hpp"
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

const MaterialDescriptors& MaterialCatalog::descriptors() const
{
    if (!descriptors_) throw std::runtime_error("Material property descriptors are not registered");
    return *descriptors_;
}
void MaterialCatalog::add(MaterialDefinition definition)
{
    if (frozen_) throw std::runtime_error("Material catalog is immutable after setup");
    if (definition.allowed_phases.empty() || std::find(definition.allowed_phases.begin(), definition.allowed_phases.end(), definition.phase) == definition.allowed_phases.end())
        throw std::runtime_error("Material phase is not allowed by its definition");
    if (definition.reference_composition) {
        std::set<std::string> names; double total = 0.0;
        for (const auto& c : definition.reference_composition->components) {
            if (c.name.empty() || !names.insert(c.name).second || !std::isfinite(c.fraction) || c.fraction < 0.0)
                throw std::runtime_error("Invalid material reference composition component");
            total += c.fraction;
        }
        if (std::abs(total - 1.0) > 1.0e-10) throw std::runtime_error("Material composition fractions must sum to one");
    }
    if (definition.id.empty() || definition.name.empty()) {
        throw std::runtime_error("Material id and name are required");
    }
    if (definitions_.count(definition.name)) {
        throw std::runtime_error("Duplicate material name: " + definition.name);
    }
    for (const auto& [name, existing] : definitions_) {
        if (existing.id == definition.id) {
            throw std::runtime_error("Duplicate material id: " + definition.id);
        }
    }
    for (const auto& [key, binding] : definition.properties) {
        const auto& descriptor = descriptors().property(key);
        if (!(binding.key == key)) throw std::runtime_error("Conflicting material property descriptor: " + key.name);
        if (canonicalUnit(binding.unit.text) != descriptor.unit.text) throw std::runtime_error("Invalid SI unit for property: " + key.name);
        if (!descriptor.phases.count(definition.phase)) throw std::runtime_error("Property descriptor does not support material phase");
        if (binding.valid_range && (!std::isfinite(binding.valid_range->minimum) || !std::isfinite(binding.valid_range->maximum) ||
            binding.valid_range->minimum > binding.valid_range->maximum)) throw std::runtime_error("Invalid material property range");
        if (binding.unit.text.empty()) throw std::runtime_error("Property unit is required: " + key.name);
        for (const auto& [parameter, value] : binding.parameters) {
            if (!std::isfinite(value)) {
                throw std::runtime_error("Non-finite material parameter " + parameter);
            }
        }
    }
    definitions_.emplace(definition.name, std::move(definition));
}

const MaterialDefinition& MaterialCatalog::get(const std::string& name) const
{
    const auto found = definitions_.find(name);
    if (found == definitions_.end()) throw std::runtime_error("Unknown material: " + name);
    return found->second;
}

bool MaterialCatalog::contains(const std::string& name) const { return definitions_.count(name) != 0; }

std::string MaterialCatalog::fingerprint() const
{
    std::ostringstream output;
    output << "catalog-v3|";
    for (const auto& [name, definition] : definitions_) {
        output << definition.id << '|' << name << '|' << definition.model << '|'
               << definition.phase;
        for (const auto& phase : definition.allowed_phases) output << "|phase=" << phase;
        for (const auto& [key, value] : definition.metadata) output << "|metadata=" << key << ':' << value;
        if (definition.reference_composition) {
            const auto& c = *definition.reference_composition;
            output << "|composition=" << static_cast<int>(c.basis) << ':' << c.source;
            auto components = c.components;
            std::sort(components.begin(), components.end(), [](const auto& a, const auto& b) { return a.name < b.name; });
            for (const auto& component : components) output << ':' << component.name << '=' << std::setprecision(17) << component.fraction;
        }
        for (const auto& [key, binding] : definition.properties) {
            output << '|';
            output << key.name << ':' << key.version << ':' << binding.unit.text << ':'
                   << binding.provider.library << ':' << binding.provider.provider << ':'
                   << binding.provider.version;
            if (binding.valid_range) output << ":range=" << std::setprecision(17) << binding.valid_range->minimum << ":" << binding.valid_range->maximum;
            if (binding.preferred_execution) output << ':' << toString(*binding.preferred_execution);
            if (binding.host_staging) output << ':' << toString(*binding.host_staging);
        for (const auto& [parameter, value] : binding.parameters) {
                output << ':' << parameter << '=' << std::setprecision(17) << value;
                const auto unit = binding.parameter_units.find(parameter);
                if (unit != binding.parameter_units.end()) output << ':' << unit->second.text;
            }
            for (const auto& [parameter, value] : binding.string_parameters)
                output << ':' << parameter << "=\"" << value << "\"";
        }
    }
    return detail::hashText(output.str());
}

} // namespace Nexus
