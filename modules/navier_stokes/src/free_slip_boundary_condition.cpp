#include "nexus/navier_stokes/free_slip_boundary_condition.hpp"

#include "nexus/navier_stokes/mfem/navier_solver.hpp"

#include <stdexcept>
#include <vector>

namespace Nexus {

FreeSlipBoundaryCondition::FreeSlipBoundaryCondition(const BoundaryConfig& config)
    : NormalValueBoundaryCondition(config.attributes, 0.0),
      TangentialFluxBoundaryCondition(config.attributes, 0.0)
{
    bool unsupported_parameter = !config.vector_value.empty() ||
                                 config.exterior_value != 0.0;
    for (const auto& [name, value] : config.parameters) {
        (void)value;
        unsupported_parameter = unsupported_parameter ||
            (name != "attributes" && name != "exterior_value");
    }
    if (unsupported_parameter) {
        throw std::runtime_error(
            "Navier free_slip currently accepts only attributes for a stationary wall");
    }
}

void FreeSlipBoundaryCondition::apply(
    mfem::navier::NavierSolver& solver, mfem::Mesh& mesh) const
{
    if (normalAttributes() != tangentialAttributes()) {
        throw std::runtime_error("Free-slip normal and tangential boundary attributes differ");
    }
    if (normalValue() != 0.0 || tangentialFlux() != 0.0) {
        throw std::runtime_error("Navier free_slip currently requires zero normal value and flux");
    }

    const auto normals = axisAlignedBoundaryNormals(mesh, normalAttributes());
    std::vector<mfem::Array<int>> markers(static_cast<std::size_t>(mesh.SpaceDimension()));
    for (auto& marker : markers) {
        marker.SetSize(mesh.bdr_attributes.Max());
        marker = 0;
    }
    for (const auto& normal : normals) {
        markers[static_cast<std::size_t>(normal.component)][normal.attribute - 1] = 1;
    }
    for (int component = 0; component < mesh.SpaceDimension(); ++component) {
        if (markers[static_cast<std::size_t>(component)].Max() == 0) { continue; }
        solver.AddVelComponentDirichletBC(
            new mfem::ConstantCoefficient(0.0),
            markers[static_cast<std::size_t>(component)], component);
    }
    // With the component-wise Laplacian used by this solver, leaving tangential
    // components unconstrained supplies the homogeneous natural flux condition.
}

} // namespace Nexus
