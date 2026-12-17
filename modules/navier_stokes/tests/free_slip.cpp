#include "nexus/boundary/boundary_marker.hpp"
#include "nexus/boundary/directional_boundary_condition.hpp"
#include "nexus/config/case_config.hpp"
#include "nexus/navier_stokes/free_slip_boundary_condition.hpp"
#include "nexus/navier_stokes/mfem/navier_solver.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

namespace {

void requireNormalComponents(mfem::Mesh& mesh, const std::vector<int>& expected)
{
    const auto normals = Nexus::axisAlignedBoundaryNormals(mesh, {});
    if (normals.size() != expected.size()) {
        throw std::runtime_error("Unexpected number of Cartesian boundary attributes");
    }
    for (std::size_t i = 0; i < normals.size(); ++i) {
        if (normals[i].attribute != static_cast<int>(i + 1) ||
            normals[i].component != expected[i]) {
            throw std::runtime_error(
                "Cartesian boundary normal component mismatch at attribute " +
                std::to_string(normals[i].attribute) + ": expected " +
                std::to_string(expected[i]) + ", got " +
                std::to_string(normals[i].component));
        }
    }
}

void requireThreeDimensionalAxisCoverage(mfem::Mesh& mesh)
{
    const auto normals = Nexus::axisAlignedBoundaryNormals(mesh, {});
    std::vector<int> counts(3, 0);
    for (const auto& normal : normals) {
        if (normal.component < 0 || normal.component >= 3) {
            throw std::runtime_error("Invalid 3D boundary normal component");
        }
        ++counts[static_cast<std::size_t>(normal.component)];
    }
    if (normals.size() != 6 || counts != std::vector<int>({2, 2, 2})) {
        throw std::runtime_error("Cartesian 3D mesh does not have two faces per axis");
    }
}

double maximumDofValue(mfem::ParGridFunction& field,
                       const mfem::Array<int>& attributes, int component,
                       const mfem::Array<int>* excluded_attributes = nullptr)
{
    mfem::Array<int> dofs;
    field.ParFESpace()->GetEssentialTrueDofs(attributes, dofs, component);
    std::set<int> excluded;
    if (excluded_attributes) {
        mfem::Array<int> excluded_dofs;
        field.ParFESpace()->GetEssentialTrueDofs(
            *excluded_attributes, excluded_dofs, component);
        excluded.insert(excluded_dofs.begin(), excluded_dofs.end());
    }
    mfem::Vector values;
    field.GetTrueDofs(values);
    double maximum = 0.0;
    for (const int dof : dofs) {
        if (!excluded.count(dof)) {
            maximum = std::max(maximum, std::abs(values[dof]));
        }
    }
    return maximum;
}

} // namespace

int main(int argc, char* argv[])
{
    try {
        Nexus::RuntimeContext runtime(argc, argv, "cpu");

        mfem::Mesh serial_2d = mfem::Mesh::MakeCartesian2D(
            4, 4, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        requireNormalComponents(serial_2d, {1, 0, 1, 0});

        mfem::Mesh rotated_2d(serial_2d);
        constexpr double inverse_sqrt_two = 0.70710678118654752440;
        for (int vertex_index = 0; vertex_index < rotated_2d.GetNV(); ++vertex_index) {
            double* vertex = rotated_2d.GetVertex(vertex_index);
            const double x = vertex[0];
            const double y = vertex[1];
            vertex[0] = inverse_sqrt_two * (x - y);
            vertex[1] = inverse_sqrt_two * (x + y);
        }
        bool oblique_rejected = false;
        try {
            (void)Nexus::axisAlignedBoundaryNormals(rotated_2d, {});
        } catch (const std::runtime_error&) {
            oblique_rejected = true;
        }
        if (!oblique_rejected) {
            throw std::runtime_error("Oblique free-slip boundary was not rejected");
        }

        mfem::Mesh serial_3d = mfem::Mesh::MakeCartesian3D(
            2, 2, 2, mfem::Element::HEXAHEDRON, 1.0, 1.0, 1.0);
        requireThreeDimensionalAxisCoverage(serial_3d);

        {
            mfem::ParMesh mesh(runtime.communicator(), serial_2d);
            mfem::navier::NavierSolver solver(&mesh, 2, 0.1);
            solver.EnablePA(false);
            solver.SetMassSolverParameters(1.0e-10, 300);
            solver.SetPressureSolverParameters(1.0e-8, 300);
            solver.SetHelmholtzSolverParameters(1.0e-8, 300);

            Nexus::BoundaryConfig slip;
            slip.type = "free_slip";
            slip.attributes = {1, 2, 4};
            Nexus::FreeSlipBoundaryCondition(slip).apply(solver, mesh);

            auto lid_marker = Nexus::boundaryMarker(mesh, {3});
            mfem::Vector lid_velocity(2);
            lid_velocity = 0.0;
            lid_velocity[0] = 0.1;
            solver.AddVelDirichletBC(
                new mfem::VectorConstantCoefficient(lid_velocity), lid_marker);

            constexpr double dt = 0.01;
            solver.Setup(dt);
            double time = 0.0;
            for (int step = 0; step < 10; ++step) {
                solver.Step(time, dt, step);
                if (!solver.MassConverged() || !solver.PressureConverged() ||
                    !solver.HelmholtzConverged()) {
                    throw std::runtime_error("Free-slip cavity solver did not converge");
                }
            }

            auto side_marker = Nexus::boundaryMarker(mesh, {2, 4});
            auto bottom_marker = Nexus::boundaryMarker(mesh, {1});
            auto top_marker = Nexus::boundaryMarker(mesh, {3});
            auto& velocity = *solver.GetCurrentVelocity();
            if (maximumDofValue(velocity, side_marker, 0, &top_marker) > 1.0e-12 ||
                maximumDofValue(velocity, bottom_marker, 1) > 1.0e-12) {
                throw std::runtime_error("Free-slip normal velocity constraint was violated");
            }
            if (maximumDofValue(velocity, top_marker, 0) < 9.0e-2) {
                throw std::runtime_error("Moving lid velocity was not applied");
            }
            if (maximumDofValue(velocity, bottom_marker, 0) < 1.0e-8) {
                throw std::runtime_error("Free-slip tangential velocity was constrained as no-slip");
            }
        }

        {
            mfem::ParMesh mesh(runtime.communicator(), serial_3d);
            mfem::navier::NavierSolver solver(&mesh, 1, 0.1);
            solver.EnablePA(false);
            solver.SetMassSolverParameters(1.0e-10, 300);
            solver.SetPressureSolverParameters(1.0e-8, 300);
            solver.SetHelmholtzSolverParameters(1.0e-8, 300);

            const auto normals = Nexus::axisAlignedBoundaryNormals(mesh, {});
            const auto lid = std::find_if(
                normals.begin(), normals.end(), [](const auto& normal) {
                    return normal.component == 2;
                });
            if (lid == normals.end()) {
                throw std::runtime_error("3D Cartesian mesh has no z-normal lid");
            }
            Nexus::BoundaryConfig slip;
            slip.type = "free_slip";
            for (const auto& normal : normals) {
                if (normal.attribute != lid->attribute) {
                    slip.attributes.push_back(normal.attribute);
                }
            }
            Nexus::FreeSlipBoundaryCondition(slip).apply(solver, mesh);

            auto lid_marker = Nexus::boundaryMarker(mesh, {lid->attribute});
            mfem::Vector lid_velocity(3);
            lid_velocity = 0.0;
            lid_velocity[0] = 0.1;
            solver.AddVelDirichletBC(
                new mfem::VectorConstantCoefficient(lid_velocity), lid_marker);
            solver.Setup(0.01);
            double time = 0.0;
            for (int step = 0; step < 2; ++step) {
                solver.Step(time, 0.01, step);
                if (!solver.MassConverged() || !solver.PressureConverged() ||
                    !solver.HelmholtzConverged()) {
                    throw std::runtime_error("3D free-slip solver did not converge");
                }
            }
            auto& velocity = *solver.GetCurrentVelocity();
            for (const auto& normal : normals) {
                if (normal.attribute == lid->attribute) { continue; }
                auto marker = Nexus::boundaryMarker(mesh, {normal.attribute});
                if (maximumDofValue(
                        velocity, marker, normal.component, &lid_marker) > 1.0e-12) {
                    throw std::runtime_error("3D free-slip normal velocity was not constrained");
                }
            }
        }

        if (runtime.isRoot()) { std::cout << "free_slip_2d_3d=pass\n"; }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "[Fatal] " << error.what() << '\n';
        return 1;
    }
}
