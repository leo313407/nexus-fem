#pragma once

#include "mfem.hpp"
#include "nexus/material/material_unit.hpp"
#include <cstdint>
#include <string>

namespace Nexus {
struct MaterialMetrics {
    std::uint64_t property_batch_evaluations = 0;
    std::uint64_t property_evaluated_points = 0;
    std::uint64_t state_projection_count = 0;
    std::uint64_t qdata_cache_hits = 0;
    std::uint64_t qdata_cache_misses = 0;
    std::uint64_t qdata_bytes_current = 0;
    std::uint64_t qdata_bytes_peak = 0;
    std::uint64_t host_staging_count = 0;
    std::uint64_t restart_rebuild_count = 0;
    std::uint64_t device_parameter_uploads = 0;
    std::uint64_t device_state_uploads = 0;
    std::uint64_t device_control_flag_downloads = 0;
};

// A request is evaluated on the consumer quadrature (not a volume average).
// The first execution contract is scalar, volume, accepted-state data.
struct PropertyRequest {
    int rank = 0;
    bool partial_assembly = false;
    std::string location = "volume";
    StateTimeLevel time_level = StateTimeLevel::Accepted;
    const mfem::IntegrationRule* integration_rule = nullptr;
};
} // namespace Nexus
