#pragma once

#include "nexus/config/case_config.hpp"
#include "mfem.hpp"

namespace Nexus {

mfem::Array<int> thermalBoundaryMarker(const BoundaryConfig& boundary,
                                       const mfem::Mesh& mesh);

} // namespace Nexus
