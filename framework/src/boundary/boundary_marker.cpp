#include "nexus/boundary/boundary_marker.hpp"

#include <stdexcept>

namespace Nexus {

mfem::Array<int> boundaryMarker(const mfem::Mesh& mesh,
                                const std::vector<int>& attributes)
{
    const int maximum = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
    mfem::Array<int> marker(maximum);
    marker = attributes.empty() ? 1 : 0;
    for (const int attribute : attributes) {
        if (attribute < 1 || attribute > maximum) {
            throw std::runtime_error("Boundary attribute is out of range: " +
                                     std::to_string(attribute));
        }
        marker[attribute - 1] = 1;
    }
    return marker;
}

void validateBoundaryCoverage(
    const mfem::Mesh& mesh,
    const std::vector<std::vector<mfem::Array<int>>>& channel_markers,
    const std::vector<std::string>& channel_names,
    const std::string& context)
{
    if (channel_markers.size() != channel_names.size()) {
        throw std::runtime_error(context + " boundary channel names do not match marker channels");
    }
    const int maximum = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
    for (std::size_t channel = 0; channel < channel_markers.size(); ++channel) {
        std::vector<int> coverage(static_cast<std::size_t>(maximum), 0);
        for (const auto& marker : channel_markers[channel]) {
            if (marker.Size() != maximum) {
                throw std::runtime_error(context + " boundary marker has an incompatible size");
            }
            for (int attribute = 0; attribute < maximum; ++attribute) {
                coverage[static_cast<std::size_t>(attribute)] += marker[attribute] != 0;
            }
        }
        for (int attribute = 0; attribute < maximum; ++attribute) {
            if (coverage[static_cast<std::size_t>(attribute)] != 1) {
                throw std::runtime_error(
                    context + " boundary attribute " + std::to_string(attribute + 1) +
                    " must be covered exactly once for channel " + channel_names[channel]);
            }
        }
    }
}

} // namespace Nexus
