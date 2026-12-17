#include "nexus/boundary/directional_boundary_condition.hpp"

#include "nexus/boundary/boundary_marker.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace Nexus {

NormalValueBoundaryCondition::NormalValueBoundaryCondition(
    std::vector<int> attributes, double value)
    : attributes_(std::move(attributes)), value_(value)
{
    if (!std::isfinite(value_)) {
        throw std::runtime_error("Normal boundary value must be finite");
    }
}

TangentialFluxBoundaryCondition::TangentialFluxBoundaryCondition(
    std::vector<int> attributes, double flux)
    : attributes_(std::move(attributes)), flux_(flux)
{
    if (!std::isfinite(flux_)) {
        throw std::runtime_error("Tangential boundary flux must be finite");
    }
}

std::vector<AxisAlignedBoundaryNormal> axisAlignedBoundaryNormals(
    mfem::Mesh& mesh, const std::vector<int>& attributes, double tolerance)
{
    if (!(tolerance > 0.0) || !std::isfinite(tolerance)) {
        throw std::runtime_error("Axis-aligned boundary tolerance must be positive and finite");
    }
    const int dimension = mesh.SpaceDimension();
    if (dimension != 2 && dimension != 3) {
        throw std::runtime_error("Axis-aligned boundary normals require a 2D or 3D mesh");
    }

    const auto selected = boundaryMarker(mesh, attributes);
    std::vector<int> local_components(static_cast<std::size_t>(selected.Size()), -1);
    mfem::Vector normal(dimension);
    int local_error = 0;
    int local_error_attribute = 0;

    for (int boundary_element = 0; boundary_element < mesh.GetNBE(); ++boundary_element) {
        const int attribute = mesh.GetBdrAttribute(boundary_element);
        if (!selected[attribute - 1]) { continue; }
        auto* transformations = mesh.GetBdrFaceTransformations(boundary_element);
        if (!transformations) {
            local_error = std::max(local_error, 1);
            local_error_attribute = attribute;
            continue;
        }
        const auto& rule = mfem::IntRules.Get(transformations->FaceGeom, 2);
        for (int point = 0; point < rule.GetNPoints(); ++point) {
            const auto& integration_point = rule.IntPoint(point);
            transformations->Face->SetIntPoint(&integration_point);
            mfem::CalcOrtho(transformations->Face->Jacobian(), normal);
            const double norm = normal.Norml2();
            if (!(norm > std::numeric_limits<double>::epsilon())) {
                local_error = std::max(local_error, 2);
                local_error_attribute = attribute;
                continue;
            }
            int component = 0;
            double maximum = std::abs(normal[0]);
            for (int d = 1; d < dimension; ++d) {
                if (std::abs(normal[d]) > maximum) {
                    maximum = std::abs(normal[d]);
                    component = d;
                }
            }
            for (int d = 0; d < dimension; ++d) {
                if (d != component && std::abs(normal[d]) > tolerance * norm) {
                    local_error = std::max(local_error, 3);
                    local_error_attribute = attribute;
                }
            }
            if (local_error == 3 && local_error_attribute == attribute) { continue; }
            int& resolved = local_components[static_cast<std::size_t>(attribute - 1)];
            if (resolved >= 0 && resolved != component) {
                local_error = std::max(local_error, 4);
                local_error_attribute = attribute;
                continue;
            }
            resolved = component;
        }
    }

    std::vector<AxisAlignedBoundaryNormal> result;
    const auto* parallel_mesh = dynamic_cast<const mfem::ParMesh*>(&mesh);
    int global_error = local_error;
    int global_error_attribute = local_error_attribute;
    if (parallel_mesh) {
        MPI_Allreduce(&local_error, &global_error, 1, MPI_INT, MPI_MAX,
                      parallel_mesh->GetComm());
        const int matching_attribute = local_error == global_error
            ? local_error_attribute : 0;
        MPI_Allreduce(&matching_attribute, &global_error_attribute, 1, MPI_INT, MPI_MAX,
                      parallel_mesh->GetComm());
    }
    if (global_error != 0) {
        const std::string prefix = "Boundary attribute " +
            std::to_string(global_error_attribute) + " ";
        if (global_error == 1) {
            throw std::runtime_error(prefix + "has no face transformation");
        }
        if (global_error == 2) {
            throw std::runtime_error(prefix + "has a degenerate normal");
        }
        if (global_error == 3) {
            throw std::runtime_error(
                prefix + "is not axis-aligned; the current directional boundary "
                "implementation supports only straight x/y/z-normal faces");
        }
        throw std::runtime_error(prefix + "contains more than one normal direction");
    }
    for (int attribute = 1; attribute <= selected.Size(); ++attribute) {
        if (!selected[attribute - 1]) { continue; }
        int minimum = local_components[static_cast<std::size_t>(attribute - 1)] < 0
            ? dimension : local_components[static_cast<std::size_t>(attribute - 1)];
        int maximum = local_components[static_cast<std::size_t>(attribute - 1)];
        if (parallel_mesh) {
            int global_minimum = dimension;
            int global_maximum = -1;
            MPI_Allreduce(&minimum, &global_minimum, 1, MPI_INT, MPI_MIN,
                          parallel_mesh->GetComm());
            MPI_Allreduce(&maximum, &global_maximum, 1, MPI_INT, MPI_MAX,
                          parallel_mesh->GetComm());
            minimum = global_minimum;
            maximum = global_maximum;
        }
        if (maximum < 0) {
            throw std::runtime_error("Boundary attribute is not present in the mesh: " +
                                     std::to_string(attribute));
        }
        if (minimum != maximum) {
            throw std::runtime_error("Boundary attribute " + std::to_string(attribute) +
                                     " has inconsistent normal directions across the mesh");
        }
        result.push_back({attribute, maximum});
    }
    if (result.empty()) {
        throw std::runtime_error("Directional boundary condition selected no boundary attributes");
    }
    return result;
}

} // namespace Nexus
