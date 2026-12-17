#pragma once

#include "mfem.hpp"

#include <array>
#include <cstdint>
#include <memory>

namespace Nexus {

struct SystemConfig;

struct TwoGroupCrossSections {
    std::array<double, 2> diffusion{}, absorption{}, nu_fission{}, speed{};
    double downscatter=0.;
    std::array<double, 7> beta{};
    double reference_temperature=0.;
};

struct TwoGroupMaterialDiagnostics {
    double k_infinity = 0.0;
    double prompt_time_scale = 0.0;
};

TwoGroupCrossSections loadTwoGroupCrossSections(const SystemConfig& config);
TwoGroupMaterialDiagnostics evaluateTwoGroupMaterialRange(
    const TwoGroupCrossSections& cross_sections,
    double minimum_temperature, double maximum_temperature);

} // namespace Nexus
