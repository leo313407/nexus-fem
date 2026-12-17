#include "nexus/heat_transfer/thermal_boundary_marker.hpp"

#include <stdexcept>

namespace Nexus {

mfem::Array<int> thermalBoundaryMarker(
    const BoundaryConfig& boundary, const mfem::Mesh& mesh)
{
    const int maximum = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
    mfem::Array<int> marker(maximum);
    marker = boundary.attributes.empty() ? 1 : 0;
    for (const int attribute : boundary.attributes) {
        if (attribute < 1 || attribute > maximum) {
            throw std::runtime_error("Transient thermal boundary attribute is out of range");
        }
        marker[attribute - 1] = 1;
    }
    return marker;
}

} // namespace Nexus
