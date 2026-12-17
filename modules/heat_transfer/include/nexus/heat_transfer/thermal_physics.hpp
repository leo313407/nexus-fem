#pragma once

#include "nexus/config/case_config.hpp"

#include "mfem.hpp"

#include <memory>
#include <string>
#include <tuple>
#include <vector>

namespace Nexus {

class CouplingGraph;
class Field;
class RuntimeContext;

struct ThermalParameters {
    std::string system_name;
    std::string source_expression;
    double diffusivity = 1.0;
    double source_value = 0.0;
    double coupling_strength = 1.0;
    std::string velocity_source_system;
    std::string heat_source_system;
    std::vector<double> advection_velocity;
    std::string stabilization = "none";
    double supg_scale = 1.0;
};

} // namespace Nexus
