#pragma once

#include "nexus/material/material_key.hpp"
#include <string>

namespace Nexus {
struct Unit {
    std::string text;
    bool operator==(const Unit& other) const { return text == other.text; }
};
std::string canonicalUnit(const std::string& unit);
enum class PropertyExecution { DeviceNative, HostStaged, HostOnly };
enum class HostStagingPoint { Setup, AcceptedStep };
enum class StateTimeLevel { Accepted, Predictor, CurrentCoupling, CurrentNonlinear };
PropertyExecution parsePropertyExecution(const std::string& value);
HostStagingPoint parseHostStagingPoint(const std::string& value);
StateTimeLevel parseStateTimeLevel(const std::string& value);
std::string toString(PropertyExecution value);
std::string toString(HostStagingPoint value);
std::string toString(StateTimeLevel value);
} // namespace Nexus
