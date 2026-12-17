#pragma once

#include "mfem.hpp"

#include <memory>
#include <vector>

namespace Nexus {

struct SystemConfig;

enum class MultigroupMaterialTerm {
    Diffusion,
    Removal,
    Scattering,
    Fission,
    InverseSpeed
};

/** Material data are stored group-major and, when requested, material-major. */
struct MultigroupCrossSections {
    std::string identity; // Resolved physical data; no registry or file-path identity.
    int groups = 0;
    int materials = 1;
    std::vector<int> attribute_material; // mesh attribute -> zero-based material
    std::vector<double> diffusion;        // [material][group]
    std::vector<double> absorption;       // [material][group]
    std::vector<double> speed;            // [material][group]
    std::vector<double> nu_fission;       // [material][group]
    std::vector<double> chi;              // [material][group]
    std::vector<double> scattering;       // [material][target][source]

    double property(const std::vector<double>& values, int group,
                    int material) const;
    double scatter(int target, int source, int material) const;
    double term(MultigroupMaterialTerm kind, int target, int source, int material) const;
};

MultigroupCrossSections loadMultigroupCrossSections(const SystemConfig& config,
                                                    const mfem::Mesh& mesh);

} // namespace Nexus
