#include "nexus/registry/component_parameter_schema.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace Nexus {
namespace {

bool matches(ComponentParameterKind kind, const ComponentParameterValue& value)
{
    switch (kind) {
    case ComponentParameterKind::Scalar:
        return std::holds_alternative<double>(value);
    case ComponentParameterKind::Vector:
        return std::holds_alternative<std::vector<double>>(value);
    case ComponentParameterKind::String:
    case ComponentParameterKind::Enum:
    case ComponentParameterKind::FieldReference:
        return std::holds_alternative<std::string>(value);
    case ComponentParameterKind::IndexOrName:
    case ComponentParameterKind::CoefficientInput:
        return std::holds_alternative<double>(value) ||
               std::holds_alternative<std::string>(value);
    case ComponentParameterKind::Boolean:
        return std::holds_alternative<bool>(value);
    }
    return false;
}

} // namespace

ComponentParameterSchema& ComponentParameterSchema::required(
    const std::string& name, ComponentParameterKind kind)
{
    definitions_[name] = {kind, true, {}, {}};
    return *this;
}

ComponentParameterSchema& ComponentParameterSchema::optional(
    const std::string& name, ComponentParameterKind kind,
    ComponentParameterValue default_value)
{
    if (!matches(kind, default_value)) {
        throw std::runtime_error("Parameter schema default has the wrong type: " + name);
    }
    definitions_[name] = {kind, false, std::move(default_value), {}};
    return *this;
}

ComponentParameterSchema& ComponentParameterSchema::enumeration(
    const std::string& name, bool required_value, std::vector<std::string> allowed,
    std::optional<std::string> default_value)
{
    if (allowed.empty()) {
        throw std::runtime_error("Enum parameter requires allowed values: " + name);
    }
    if (default_value &&
        std::find(allowed.begin(), allowed.end(), *default_value) == allowed.end()) {
        throw std::runtime_error("Enum parameter default is not allowed: " + name);
    }
    ComponentParameterDefinition definition;
    definition.kind = ComponentParameterKind::Enum;
    definition.required = required_value;
    if (default_value) { definition.default_value = *default_value; }
    definition.allowed_values = std::move(allowed);
    definitions_[name] = std::move(definition);
    return *this;
}

ComponentParameterSchema& ComponentParameterSchema::describe(
    const std::string& name, std::string description, std::string unit)
{
    auto& d = definitions_.at(name); d.description = std::move(description); d.unit = std::move(unit);
    return *this;
}

ComponentParameterSchema& ComponentParameterSchema::range(const std::string& name, double minimum, double maximum) {
    if (!std::isfinite(minimum) || !std::isfinite(maximum) || minimum > maximum)
        throw std::runtime_error("Invalid component parameter range: " + name);
    auto& d = definitions_.at(name);
    if (d.kind != ComponentParameterKind::Scalar) throw std::runtime_error("Range requires a scalar parameter: " + name);
    d.minimum = minimum; d.maximum = maximum;
    return *this;
}

ComponentParameters ComponentParameterSchema::resolve(
    const ComponentParameters& supplied, const std::set<std::string>& fields) const
{
    ComponentParameters result;
    for (const auto& [name, value] : supplied) {
        if (!definitions_.count(name)) {
            throw std::runtime_error("Unknown component parameter: " + name);
        }
    }
    auto effective=supplied;
    for(const auto& item:definitions_)if(!effective.count(item.first)&&item.second.default_value)
        effective.emplace(item.first,*item.second.default_value);
    for (const auto& [name, definition] : definitions_) {
        const auto found = effective.find(name);
        if (found == effective.end()) {
            if (definition.required && !definition.default_value) {
                throw std::runtime_error("Required component parameter is missing: " + name);
            }
            continue;
        }
        if (!matches(definition.kind, found->second)) {
            throw std::runtime_error("Component parameter has the wrong type: " + name);
        }
        if (const auto* number = std::get_if<double>(&found->second)) {
            if (!std::isfinite(*number)) throw std::runtime_error("Non-finite component parameter: " + name);
        }
        if (const auto* vector = std::get_if<std::vector<double>>(&found->second))
            for (double number : *vector) if (!std::isfinite(number)) throw std::runtime_error("Non-finite component parameter: " + name);
        if (definition.kind == ComponentParameterKind::Enum) {
            const auto& value = std::get<std::string>(found->second);
            if (std::find(definition.allowed_values.begin(),
                          definition.allowed_values.end(), value) ==
                definition.allowed_values.end()) {
                throw std::runtime_error("Component enum parameter has an invalid value: " +
                                         name + "=" + value);
            }
        }
        if (definition.kind == ComponentParameterKind::FieldReference && !fields.empty() &&
            !fields.count(std::get<std::string>(found->second)) &&
            !(!supplied.count(name) && std::get<std::string>(found->second).empty())) {
            throw std::runtime_error("Component parameter references an unknown field: " + name);
        }
        result.emplace(name, found->second);
    }
    for (const auto& entry : result) {
        const auto& d = definitions_.at(entry.first);
        if (const auto* v = std::get_if<double>(&entry.second))
            if ((d.minimum && *v < *d.minimum) || (d.maximum && *v > *d.maximum))
                throw std::runtime_error("Component parameter outside declared range: " + entry.first);
    }
    return result;
}

} // namespace Nexus
