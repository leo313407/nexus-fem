#pragma once

#include "nexus/config/case_config.hpp"

#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace Nexus {

enum class ComponentParameterKind {
    Scalar,
    Vector,
    String,
    Enum,
    FieldReference,
    CoefficientInput,
    Boolean,
    IndexOrName
};

struct ComponentParameterDefinition {
    ComponentParameterKind kind = ComponentParameterKind::String;
    bool required = false;
    std::optional<ComponentParameterValue> default_value;
    std::vector<std::string> allowed_values;
    std::string description;
    std::string unit;
    std::optional<double> minimum, maximum;
};

class ComponentParameterSchema {
public:
    ComponentParameterSchema& required(const std::string& name,
                                       ComponentParameterKind kind);
    ComponentParameterSchema& optional(const std::string& name,
                                       ComponentParameterKind kind,
                                       ComponentParameterValue default_value);
    ComponentParameterSchema& enumeration(const std::string& name, bool required,
                                          std::vector<std::string> allowed,
                                          std::optional<std::string> default_value = {});

    ComponentParameters resolve(const ComponentParameters& supplied,
                                const std::set<std::string>& fields = {}) const;
    ComponentParameterSchema& describe(const std::string& name, std::string description,
                                       std::string unit = {});
    ComponentParameterSchema& range(const std::string& name, double minimum, double maximum);
    const std::map<std::string, ComponentParameterDefinition>& definitions() const { return definitions_; }
    bool empty() const noexcept { return definitions_.empty(); }

private:
    std::map<std::string, ComponentParameterDefinition> definitions_;
};

} // namespace Nexus
