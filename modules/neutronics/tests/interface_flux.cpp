#include "nexus/coupling/transfer_operator.hpp"
#include "nexus/neutronics/frozen_formulas.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include "mfem.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

double flux(const mfem::Vector& x) { return 1.0 + x[1]; }

int boundaryAtX(mfem::Mesh& mesh, double x)
{
    mfem::IntegrationPoint center;
    center.x = 0.5;
    mfem::Vector physical(mesh.SpaceDimension());
    for (int be = 0; be < mesh.GetNBE(); ++be) {
        mesh.GetBdrElementTransformation(be)->Transform(center, physical);
        if (std::abs(physical[0] - x) < 1.0e-12) {
            return mesh.GetBdrAttribute(be);
        }
    }
    throw std::runtime_error("interface boundary was not found");
}

} // namespace

int main(int argc, char* argv[])
{
    try {
        std::string device = "cpu";
        if (argc == 3 && std::string(argv[1]) == "--device") { device = argv[2]; }
        else if (argc != 1) {
            throw std::runtime_error("Usage: interface_flux [--device cpu|cuda]");
        }
        Nexus::RuntimeContext runtime(argc, argv, device);
        mfem::Mesh source_mesh = mfem::Mesh::MakeCartesian2D(
            4, 5, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        mfem::Mesh target_mesh = mfem::Mesh::MakeCartesian2D(
            7, 8, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        for (int vertex = 0; vertex < target_mesh.GetNV(); ++vertex) {
            target_mesh.GetVertex(vertex)[0] += 1.0;
        }
        const int source_attribute = boundaryAtX(source_mesh, 1.0);
        const int target_attribute = boundaryAtX(target_mesh, 1.0);
        mfem::H1_FECollection source_collection(2, 2);
        mfem::H1_FECollection target_collection(1, 2);
        mfem::FiniteElementSpace source_space(&source_mesh, &source_collection);
        mfem::FiniteElementSpace target_space(&target_mesh, &target_collection);
        mfem::GridFunction source(&source_space);
        mfem::GridFunction target(&target_space);
        mfem::FunctionCoefficient coefficient(flux);
        source.ProjectCoefficient(coefficient);

        Nexus::InterfaceFluxTransfer transfer({source_attribute}, {target_attribute});
        transfer.setup(source_space, target_space);
        transfer.apply(source, target);
        const auto diagnostics = transfer.diagnostics();

        mfem::GridFunction temperature(&source_space);
        mfem::GridFunction fission_flux(&source_space);
        temperature = 10.0;
        fission_flux = 2.0;
        Nexus::FrozenResponseCoefficient feedback(
            source_space, Nexus::linearFeedbackResponse(0.2, 0.02, 0.0), {&temperature});
        Nexus::FrozenResponseCoefficient fission(
            source_space, Nexus::fissionHeatResponse(3.0, 4.0, 0.01, 5.0),
            {&temperature, &fission_flux});
        const double feedback_error = feedback.data().Max() - 0.4;
        const double fission_error = fission.data().Max() - 22.8;
        temperature = 20.0;
        fission_flux = 3.0;
        feedback.update({0.0, 2});
        fission.update({0.0, 2});
        const double refreshed_feedback_error = feedback.data().Max() - 0.6;
        const double refreshed_fission_error = fission.data().Max() - 30.6;
        const auto feedback_refreshes = feedback.refreshCount();
        feedback.update({0.0, 2});
        const bool duplicate_revision_skipped =
            feedback.refreshCount() == feedback_refreshes;

        bool invalid_attribute_rejected = false;
        try {
            Nexus::InterfaceFluxTransfer invalid({999}, {target_attribute});
            invalid.setup(source_space, target_space);
        } catch (const std::exception&) { invalid_attribute_rejected = true; }

        mfem::FiniteElementSpace vector_space(&source_mesh, &source_collection, 2);
        bool vector_flux_rejected = false;
        try {
            Nexus::InterfaceFluxTransfer invalid({source_attribute}, {target_attribute});
            invalid.setup(vector_space, target_space);
        } catch (const std::exception&) { vector_flux_rejected = true; }

        const double source_integral = diagnostics.at("source_interface_flux_integral");
        const double target_integral = diagnostics.at("target_interface_flux_integral");
        const double residual = diagnostics.at("interface_flux_conservation_residual");
        const bool accepted = std::abs(source_integral - 1.5) < 1.0e-12 &&
                              std::abs(target_integral + 1.5) < 1.0e-12 &&
                              residual < 1.0e-13 && invalid_attribute_rejected &&
                              vector_flux_rejected &&
                              std::abs(feedback_error) < 1.0e-14 &&
                              std::abs(fission_error) < 1.0e-13 &&
                              std::abs(refreshed_feedback_error) < 1.0e-14 &&
                              std::abs(refreshed_fission_error) < 1.0e-13 &&
                              duplicate_revision_skipped;
        std::cout.precision(17);
        std::cout << "device=" << device
                  << " source_flux=" << source_integral
                  << " target_flux=" << target_integral
                  << " residual=" << residual
                  << " orientation=" << diagnostics.at("interface_orientation_sign")
                  << " quadrature_points=" << diagnostics.at("interface_quadrature_points")
                  << " feedback_error=" << feedback_error
                  << " fission_error=" << fission_error
                  << " refreshed_feedback_error=" << refreshed_feedback_error
                  << " refreshed_fission_error=" << refreshed_fission_error
                  << " duplicate_revision_skipped=" << duplicate_revision_skipped
                  << " invalid_attribute_rejected=" << invalid_attribute_rejected
                  << " vector_flux_rejected=" << vector_flux_rejected << '\n';
        return accepted ? 0 : 2;
    } catch (const std::exception& error) {
        std::cerr << "[Fatal] " << error.what() << '\n';
        return 1;
    }
}
