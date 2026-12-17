#pragma once

#include "mfem.hpp"

#include <string>
#include <vector>

namespace Nexus {

mfem::Array<int> boundaryMarker(const mfem::Mesh& mesh,
                                const std::vector<int>& attributes);

void validateBoundaryCoverage(
    const mfem::Mesh& mesh,
    const std::vector<std::vector<mfem::Array<int>>>& channel_markers,
    const std::vector<std::string>& channel_names,
    const std::string& context);

} // namespace Nexus
