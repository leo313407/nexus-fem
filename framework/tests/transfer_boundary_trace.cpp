#include "nexus/coupling/transfer_operator.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include "mfem.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

double traceFunction(const mfem::Vector& x) { return x[0] + 2.0 * x[1]; }

int boundaryAttributeAtX(mfem::Mesh& mesh, double x)
{
    mfem::IntegrationPoint center;
    center.x = 0.5;
    mfem::Vector physical(mesh.SpaceDimension());
    for (int element = 0; element < mesh.GetNBE(); ++element) {
        mesh.GetBdrElementTransformation(element)->Transform(center, physical);
        if (std::abs(physical[0] - x) < 1.0e-12) {
            return mesh.GetBdrAttribute(element);
        }
    }
    throw std::runtime_error("Could not find requested Cartesian boundary");
}

int absoluteDof(int dof) { return dof >= 0 ? dof : -1 - dof; }
double dofSign(int dof) { return dof >= 0 ? 1.0 : -1.0; }

} // namespace

int main(int argc, char* argv[])
{
    try {
        std::string device = "cpu";
        if (argc == 3 && std::string(argv[1]) == "--device") { device = argv[2]; }
        else if (argc != 1) { throw std::runtime_error("Usage: transfer_boundary_trace [--device cpu|cuda]"); }
        Nexus::RuntimeContext runtime(argc, argv, device);

        mfem::Mesh solid_mesh = mfem::Mesh::MakeCartesian2D(
            4, 5, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        mfem::Mesh fluid_mesh = mfem::Mesh::MakeCartesian2D(
            6, 7, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        for (int vertex = 0; vertex < fluid_mesh.GetNV(); ++vertex) {
            fluid_mesh.GetVertex(vertex)[0] += 1.0;
        }
        const int interface_attribute = boundaryAttributeAtX(fluid_mesh, 1.0);
        const int exterior_attribute = boundaryAttributeAtX(fluid_mesh, 2.0);

        mfem::H1_FECollection source_collection(2, 2);
        mfem::H1_FECollection target_collection(1, 2);
        mfem::FiniteElementSpace source_space(&solid_mesh, &source_collection);
        mfem::FiniteElementSpace target_space(&fluid_mesh, &target_collection);
        mfem::GridFunction source(&source_space);
        mfem::GridFunction target(&target_space);
        mfem::FunctionCoefficient coefficient(traceFunction);
        source.ProjectCoefficient(coefficient);

        Nexus::BoundaryTraceTransfer transfer({interface_attribute});
        transfer.setup(source_space, target_space);
        transfer.apply(source, target);

        double maximum_error = 0.0;
        mfem::Array<int> dofs;
        mfem::Vector physical(2);
        const double* target_data = target.HostRead();
        for (int element = 0; element < fluid_mesh.GetNBE(); ++element) {
            if (fluid_mesh.GetBdrAttribute(element) != interface_attribute) { continue; }
            target_space.GetBdrElementDofs(element, dofs);
            const auto& nodes = target_space.GetBE(element)->GetNodes();
            auto* transformation = fluid_mesh.GetBdrElementTransformation(element);
            for (int local = 0; local < dofs.Size(); ++local) {
                transformation->Transform(nodes.IntPoint(local), physical);
                const double actual = dofSign(dofs[local]) * target_data[absoluteDof(dofs[local])];
                maximum_error = std::max(maximum_error,
                                         std::abs(actual - traceFunction(physical)));
            }
        }

        bool exterior_rejected = false;
        try {
            Nexus::BoundaryTraceTransfer invalid({exterior_attribute});
            invalid.setup(source_space, target_space);
        } catch (const std::exception&) {
            exterior_rejected = true;
        }
        const auto diagnostics = transfer.diagnostics();
        const bool accepted = maximum_error < 1.0e-12 &&
                              diagnostics.at("trace_boundary_points") > 0.0 &&
                              diagnostics.at("trace_coverage_fraction") == 1.0 &&
                              exterior_rejected;
        std::cout.precision(17);
        std::cout << "device=" << device
                  << " trace_points=" << diagnostics.at("trace_boundary_points")
                  << " max_trace_error=" << maximum_error
                  << " exterior_rejected=" << exterior_rejected << std::endl;
        return accepted ? 0 : 2;
    } catch (const std::exception& error) {
        std::cerr << "[Fatal] " << error.what() << std::endl;
        return 1;
    }
}
