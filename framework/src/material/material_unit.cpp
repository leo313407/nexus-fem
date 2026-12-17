#include "nexus/material/material_unit.hpp"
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

std::string canonicalUnit(const std::string& unit)
{
    const auto value = detail::trim(unit);
    if (value == "kg/m3" || value == "kg/m^3") return "kg/m3";
    if (value == "J/(kg K)" || value == "J/(kg*K)" || value == "J/(kg·K)") return "J/(kg K)";
    if (value == "W/(m K)" || value == "W/(m*K)" || value == "W/(m·K)") return "W/(m K)";
    if (value == "W/m3" || value == "W/m^3") return "W/m3";
    if (value == "W/m2" || value == "W/m^2") return "W/m2";
    if (value == "W/(m2 K)" || value == "W/(m^2 K)" || value == "W/(m2*K)") return "W/(m2 K)";
    if (value == "Pa" || value == "pascal" || value == "pascals") return "Pa";
    if (value == "K") return "K";
    if (value == "C" || value == "degC" || value == "°C") return "C";
    if (value == "1/K" || value == "K^-1") return "1/K";
    if (value == "1") return "1";
    return value;
}

PropertyExecution parsePropertyExecution(const std::string& value)
{
    if (value == "device_native" || value == "DeviceNative") return PropertyExecution::DeviceNative;
    if (value == "host_staged" || value == "HostStaged") return PropertyExecution::HostStaged;
    if (value == "host_only" || value == "HostOnly") return PropertyExecution::HostOnly;
    throw std::runtime_error("Unknown property execution: " + value);
}

HostStagingPoint parseHostStagingPoint(const std::string& value)
{
    if (value == "setup" || value == "Setup") return HostStagingPoint::Setup;
    if (value == "accepted_step" || value == "AcceptedStep") return HostStagingPoint::AcceptedStep;
    throw std::runtime_error("Unknown host staging point: " + value);
}

StateTimeLevel parseStateTimeLevel(const std::string& value)
{
    if (value == "accepted") return StateTimeLevel::Accepted;
    if (value == "predictor") return StateTimeLevel::Predictor;
    if (value == "current_coupling") return StateTimeLevel::CurrentCoupling;
    if (value == "current_nonlinear") return StateTimeLevel::CurrentNonlinear;
    throw std::runtime_error("Unknown state time level: " + value);
}

std::string toString(PropertyExecution value)
{
    switch (value) {
    case PropertyExecution::DeviceNative: return "device_native";
    case PropertyExecution::HostStaged: return "host_staged";
    case PropertyExecution::HostOnly: return "host_only";
    }
    return "unknown";
}

std::string toString(HostStagingPoint value)
{
    return value == HostStagingPoint::Setup ? "setup" : "accepted_step";
}

std::string toString(StateTimeLevel value)
{
    switch (value) {
    case StateTimeLevel::Accepted: return "accepted";
    case StateTimeLevel::Predictor: return "predictor";
    case StateTimeLevel::CurrentCoupling: return "current_coupling";
    case StateTimeLevel::CurrentNonlinear: return "current_nonlinear";
    }
    return "unknown";
}

} // namespace Nexus
