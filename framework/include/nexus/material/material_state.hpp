#pragma once

#include "mfem.hpp"
#include "nexus/material/material_key.hpp"
#include "nexus/material/material_unit.hpp"
#include <cstdint>
#include <string>

namespace Nexus {

// Runtime state for one scalar material dependency. The store owns the
// lifecycle and revision bookkeeping; this value describes the currently
// bound source consumed by providers.
struct MaterialState {
    const mfem::GridFunction* field = nullptr;
    const mfem::QuadratureFunction* quadrature = nullptr;
    double uniform = 0.0;
    std::string source_kind = "field";
    std::string source_id;
    Unit unit;
    StateTimeLevel time_level = StateTimeLevel::Accepted;
    std::uint64_t generation = 1;
    std::uint64_t revision = 0;
};

struct DependencySignature {
    std::string value;
    std::uint64_t generation = 0;
    std::uint64_t revision = 0;
    bool operator==(const DependencySignature& other) const { return value == other.value && generation == other.generation && revision == other.revision; }
};

} // namespace Nexus
