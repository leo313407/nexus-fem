#include "nexus/neutronics/two_group_cross_sections.hpp"

#include "nexus/config/case_config.hpp"
#include "nexus/config/system_settings.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

namespace Nexus {
namespace {

double temperatureValue(const TwoGroupCrossSections& xs, double reference,
                        int coefficient_index, double temperature)
{
    if (!std::isfinite(temperature) || temperature <= 0.0) {
        throw std::runtime_error("Two-group temperature must be finite and positive");
    }
    const double exponent = xs.beta[static_cast<std::size_t>(coefficient_index)] *
        (temperature - xs.reference_temperature);
    if (exponent > 700.0 || exponent < -700.0) {
        throw std::runtime_error("Two-group exponential temperature feedback overflow");
    }
    return reference * std::exp(exponent);
}

} // namespace

TwoGroupCrossSections loadTwoGroupCrossSections(const SystemConfig& config)
{
    TwoGroupCrossSections result;
    const auto diffusion = systemVector(config, "diffusion");
    const auto absorption = systemVector(config, "absorption");
    const auto nu_fission = systemVector(config, "nu_fission");
    const auto speed = systemVector(config, "neutron_speed");
    const auto beta = systemVector(config, "temperature_coefficients");
    if(diffusion.empty()||absorption.empty()||nu_fission.empty()||speed.empty()||beta.empty())
        throw std::runtime_error("Two-group material requires explicit diffusion, absorption, nu_fission, neutron_speed and temperature_coefficients");
    if (!diffusion.empty()) {
        if (diffusion.size() != 2) { throw std::runtime_error("diffusion must contain D1 and D2"); }
        std::copy(diffusion.begin(), diffusion.end(), result.diffusion.begin());
    }
    if (!absorption.empty()) {
        if (absorption.size() != 2) {
            throw std::runtime_error("absorption must contain Sigma_a1 and Sigma_a2");
        }
        std::copy(absorption.begin(), absorption.end(), result.absorption.begin());
    }
    if (!nu_fission.empty()) {
        if (nu_fission.size() != 2) {
            throw std::runtime_error("nu_fission must contain nuSigma_f1 and nuSigma_f2");
        }
        std::copy(nu_fission.begin(), nu_fission.end(), result.nu_fission.begin());
    }
    if (!speed.empty()) {
        if (speed.size() != 2) {
            throw std::runtime_error("neutron_speed must contain v1 and v2");
        }
        std::copy(speed.begin(), speed.end(), result.speed.begin());
    }
    if (!beta.empty()) {
        if (beta.size() != 7) {
            throw std::runtime_error(
                "temperature_coefficients must contain beta_D1, beta_D2, beta_a1, "
                "beta_a2, beta_s12, beta_nuf1, beta_nuf2");
        }
        std::copy(beta.begin(), beta.end(), result.beta.begin());
    }
    result.downscatter = systemReal(config, "downscatter", std::numeric_limits<double>::quiet_NaN());
    result.reference_temperature = systemReal(
        config, "reference_temperature", std::numeric_limits<double>::quiet_NaN());

    for (const double value : result.diffusion) {
        if (!std::isfinite(value) || value <= 0.0) {
            throw std::runtime_error("Two-group diffusion coefficients must be positive");
        }
    }
    for (const double value : result.absorption) {
        if (!std::isfinite(value) || value < 0.0) {
            throw std::runtime_error("Two-group absorption cross sections must be nonnegative");
        }
    }
    for (const double value : result.nu_fission) {
        if (!std::isfinite(value) || value < 0.0) {
            throw std::runtime_error("Two-group nu-fission cross sections must be nonnegative");
        }
    }
    if (!std::isfinite(result.downscatter) || result.downscatter < 0.0) {
        throw std::runtime_error("Two-group downscatter cross section must be nonnegative");
    }
    if (result.absorption[1] <= 0.0 || result.absorption[0] + result.downscatter <= 0.0) {
        throw std::runtime_error(
            "Two-group fixed-source library requires positive thermal absorption and fast removal");
    }
    for (const double value : result.speed) {
        if (!std::isfinite(value) || value <= 0.0) {
            throw std::runtime_error("Two-group neutron speeds must be positive");
        }
    }
    for (const double value : result.beta) {
        if (!std::isfinite(value)) {
            throw std::runtime_error("Two-group temperature coefficients must be finite");
        }
    }
    if (!std::isfinite(result.reference_temperature) || result.reference_temperature <= 0.0) {
        throw std::runtime_error("Two-group reference temperature must be positive");
    }
    return result;
}

TwoGroupMaterialDiagnostics evaluateTwoGroupMaterialRange(
    const TwoGroupCrossSections& xs, double minimum_temperature,
    double maximum_temperature)
{
    if (!std::isfinite(minimum_temperature) || !std::isfinite(maximum_temperature) ||
        minimum_temperature <= 0.0 || maximum_temperature < minimum_temperature) {
        throw std::runtime_error("Two-group temperature range is invalid");
    }
    TwoGroupMaterialDiagnostics result;
    result.prompt_time_scale = std::numeric_limits<double>::infinity();
    constexpr int samples = 32;
    for (int sample = 0; sample <= samples; ++sample) {
        const double fraction = static_cast<double>(sample) / samples;
        const double temperature = minimum_temperature +
            fraction * (maximum_temperature - minimum_temperature);
        const double a1 = temperatureValue(xs, xs.absorption[0], 2, temperature);
        const double a2 = temperatureValue(xs, xs.absorption[1], 3, temperature);
        const double s12 = temperatureValue(xs, xs.downscatter, 4, temperature);
        const double nf1 = temperatureValue(xs, xs.nu_fission[0], 5, temperature);
        const double nf2 = temperatureValue(xs, xs.nu_fission[1], 6, temperature);
        result.k_infinity = std::max(
            result.k_infinity,
            nf1 / (a1 + s12) + s12 * nf2 / ((a1 + s12) * a2));
        result.prompt_time_scale = std::min(
            result.prompt_time_scale,
            std::min(1.0 / (xs.speed[0] * (a1 + s12)),
                     1.0 / (xs.speed[1] * a2)));
    }
    return result;
}

} // namespace Nexus
