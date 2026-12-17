#pragma once

#include "mfem.hpp"
#include "nexus/material/material_definition.hpp"
#include "nexus/material/material_property_coefficient.hpp"
#include "nexus/material/property_provider.hpp"

#include <algorithm>
#include <cctype>
#include <iomanip>
#include <memory>
#include <sstream>
#include <stdexcept>

namespace Nexus::detail {

inline std::string trim(std::string value)
{
    value.erase(value.begin(), std::find_if(value.begin(), value.end(),
                                            [](unsigned char c) { return !std::isspace(c); }));
    value.erase(std::find_if(value.rbegin(), value.rend(),
                             [](unsigned char c) { return !std::isspace(c); }).base(), value.end());
    return value;
}

inline std::string hashText(const std::string& text)
{
    std::uint64_t hash = 14695981039346656037ULL;
    for (const unsigned char byte : text) { hash ^= byte; hash *= 1099511628211ULL; }
    std::ostringstream output;
    output << std::hex << std::setfill('0') << std::setw(16) << hash;
    return output.str();
}

inline void addBindingIdentity(std::ostringstream& output, const PropertyBinding& binding,
                               const PropertyProvider& provider)
{
    output << binding.key.name << ':' << binding.key.version << '|' << binding.unit.text << '|'
           << binding.provider.library << '|' << binding.provider.provider << '|'
           << binding.provider.version << '|' << provider.dataHash() << '|';
    if (binding.preferred_execution) output << toString(*binding.preferred_execution);
    output << '|';
    if (binding.host_staging) output << toString(*binding.host_staging);
    if (binding.valid_range)
        output << "|range=" << std::setprecision(17) << binding.valid_range->minimum << ':'
               << binding.valid_range->maximum;
    for (const auto& [name, value] : binding.parameters) {
        output << name << '=' << std::setprecision(17) << value << ':';
        const auto unit = binding.parameter_units.find(name);
        if (unit != binding.parameter_units.end()) output << unit->second.text;
        output << ';';
    }
    for (const auto& [name, value] : binding.string_parameters)
        output << name << "=\"" << value << "\";";
}

inline std::unique_ptr<mfem::QuadratureSpace> consumerQuadrature(
    mfem::FiniteElementSpace& space, const PropertyRequest& request)
{
    if (request.rank != 0 || request.location != "volume" ||
        request.time_level != StateTimeLevel::Accepted)
        throw std::runtime_error("Material requests support only scalar volume accepted-state data");
    if (space.GetMesh()->GetNE()) space.GetMesh()->EnsureNodes();
    if (request.integration_rule)
        return std::make_unique<mfem::QuadratureSpace>(*space.GetMesh(), *request.integration_rule);
    if (!space.GetMesh()->GetNE()) return std::make_unique<mfem::QuadratureSpace>(space.GetMesh(), 2);
    return std::make_unique<mfem::QuadratureSpace>(*space.GetMesh(),
        mfem::MassIntegrator::GetRule(*space.GetTypicalFE(), *space.GetTypicalFE(),
                                      *space.GetMesh()->GetTypicalElementTransformation()));
}

} // namespace Nexus::detail
