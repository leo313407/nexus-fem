#include "nexus/material/material_runtime.hpp"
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

void MaterialRuntime::initialize(
    const CaseConfig& config, const std::map<std::string, std::unique_ptr<mfem::Mesh>>& meshes,
    MPI_Comm comm)
{
    catalog = MaterialCatalog{&providers.descriptors};
    maps.clear();
    for (const auto& material : config.materials) {
        if (!models_.count(material.model)) throw std::runtime_error("Unknown material model: " + material.model);
        MaterialDefinition definition = models_.at(material.model);
        definition.id = material.id.empty() ? material.name : material.id;
        definition.name = material.name;
        definition.model = material.model;
        definition.phase = material.phase;
        if (!material.allowed_phases.empty()) definition.allowed_phases = material.allowed_phases;
        for (const auto& [key,value] : material.metadata) definition.metadata[key]=value;
        if (!material.composition_basis.empty()) {
            CompositionSpec c;
            if (material.composition_basis == "mass_fraction") c.basis = CompositionSpec::Basis::MassFraction;
            else if (material.composition_basis == "atom_fraction") c.basis = CompositionSpec::Basis::AtomFraction;
            else if (material.composition_basis == "mole_fraction") c.basis = CompositionSpec::Basis::MoleFraction;
            else throw std::runtime_error("Unknown composition fraction basis");
            c.source = material.composition_source;
            for (const auto& [name, fraction] : material.composition) c.components.push_back({name, fraction});
            definition.reference_composition = std::move(c);
        }
        for (const auto& [name, property] : material.properties) {
            PropertyBinding binding;
            binding.key = {name, 1};
            binding.unit = {canonicalUnit(property.unit)};
            const auto separator = property.provider.find('.');
            binding.provider.library = separator == std::string::npos ? "" : property.provider.substr(0, separator);
            binding.provider.provider = property.provider;
            binding.provider.version = property.provider_version;
            binding.parameters = property.parameters;
            binding.string_parameters = property.string_parameters;
            for (const auto& [name, unit] : property.parameter_units) {
                binding.parameter_units.emplace(name, Unit{canonicalUnit(unit)});
            }
            if (property.has_value && !property.parameters.empty()) throw std::runtime_error("Property value conflicts with parameters");
            if (property.parameters.empty() && property.has_value) {
                binding.parameters["value"] = property.value;
                binding.parameter_units["value"] = binding.unit;
            }
            if (property.valid_range) binding.valid_range = NumericRange{property.valid_range->first, property.valid_range->second};
            const auto provider = providers.resolve(binding.provider);
            binding.provider.provider = provider->name();
            binding.provider.version = provider->version();
            const auto resolved_separator = provider->name().find('.');
            binding.provider.library = resolved_separator == std::string::npos
                ? std::string() : provider->name().substr(0, resolved_separator);
            for (const auto& [parameter, value] : binding.parameters)
                if (!binding.parameter_units.count(parameter)) throw std::runtime_error("Material parameter requires SI unit: " + parameter);
            if (binding.unit.text != providers.descriptors.property(binding.key).unit.text)
                throw std::runtime_error("Material property requires matching SI unit: " + name);
            provider->validateBinding(binding);
            if (!property.execution.empty()) binding.preferred_execution = parsePropertyExecution(property.execution);
            if (!property.staging.empty()) binding.host_staging = parseHostStagingPoint(property.staging);
            definition.properties.insert_or_assign(binding.key, std::move(binding));
        }
        catalog.add(std::move(definition));
    }

    catalog.freeze();
    for (const auto& map : config.material_maps) {
        const auto mesh = meshes.find(map.mesh);
        if (mesh == meshes.end()) throw std::runtime_error("Material map references unknown mesh: " + map.mesh);
        std::vector<std::pair<std::string, std::vector<int>>> assignments;
        for (const auto& assignment : map.assignments) {
            assignments.emplace_back(assignment.material, assignment.attributes);
        }
        std::set<std::string> names;
        for (const auto& material : config.materials) names.insert(material.name);
        if (!maps.emplace(map.name, std::make_unique<RegionMaterialMap>(
                                  *mesh->second, map.name, assignments, names, comm)).second) {
            throw std::runtime_error("Duplicate material map: " + map.name);
        }
    }
}

const RegionMaterialMap& MaterialRuntime::map(const std::string& name) const
{
    const auto found = maps.find(name);
    if (found == maps.end()) throw std::runtime_error("Unknown material map: " + name);
    return *found->second;
}

std::string MaterialRuntime::propertyIdentity(const std::string& map_name, PropertyKey key) const
{
    const auto& region = map(map_name);
    MaterialCatalog selected{&providers.descriptors};
    std::ostringstream identity;
    identity << "used-property-v1|" << region.fingerprint();
    const auto& descriptor=providers.descriptors.property(key);
    identity << '|' << descriptor.unit.text << '|' << descriptor.rank << '|' << descriptor.strictly_positive;
    for(const auto& phase:descriptor.phases)identity << '|' << phase;
    for (const auto& name : region.materialNames()) {
        auto definition = catalog.get(name);
        const auto binding = definition.properties.at(key);
        definition.properties.clear();
        definition.properties.emplace(key,binding);
        selected.add(std::move(definition));
        const auto provider = providers.resolve(binding.provider);
        detail::addBindingIdentity(identity,binding,*provider);
        for (const auto& input : provider->dependencies())
            identity << '|' << input.key.name << ':' << input.key.version << ':' << input.unit.text;
    }
    identity << '|' << selected.fingerprint();
    return detail::hashText(identity.str());
}

std::string MaterialRuntime::fingerprint() const
{
    std::ostringstream output;
    output << "material-runtime-v1|catalog=" << catalog.fingerprint()
           << "|providers=" << providers.fingerprint();
    for (const auto& [name, map] : maps) {
        output << "|map=" << name << ':' << map->fingerprint();
    }
    return detail::hashText(output.str());
}
std::map<std::string, std::string> MaterialRuntime::checkpointMetadata() const
{
    std::map<std::string, std::string> metadata;
    metadata["material_fingerprint"] = fingerprint();
    metadata["catalog_fingerprint"] = catalog.fingerprint();
    metadata["provider_data_fingerprint"] = providers.fingerprint();
    metadata["state_generation"] = std::to_string(states.generation());
    for (const auto& [name, map] : maps) {
        metadata["map_fingerprint." + name] = map->fingerprint();
    }
    return metadata;
}

} // namespace Nexus
