#include "nexus/coupling/transfer_operator.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include "mfem.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

double sourceFunction(const mfem::Vector& x) { return 2.0 + x[0] + 0.5 * x[1]; }

} // namespace

int main(int argc, char* argv[])
{
    try {
        std::string device = "cpu";
        if (argc == 3 && std::string(argv[1]) == "--device") { device = argv[2]; }
        else if (argc != 1) { throw std::runtime_error("Usage: transfer_partial_overlap [--device cpu|cuda]"); }
        Nexus::RuntimeContext runtime(argc, argv, device);

        mfem::Mesh source_mesh = mfem::Mesh::MakeCartesian2D(
            6, 6, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        mfem::Mesh target_mesh = mfem::Mesh::MakeCartesian2D(
            8, 6, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        for (int vertex = 0; vertex < target_mesh.GetNV(); ++vertex) {
            target_mesh.GetVertex(vertex)[0] += 0.5;
        }
        mfem::H1_FECollection source_collection(2, 2);
        mfem::H1_FECollection target_collection(1, 2);
        mfem::FiniteElementSpace source_space(&source_mesh, &source_collection);
        mfem::FiniteElementSpace target_space(&target_mesh, &target_collection);
        mfem::GridFunction source(&source_space);
        mfem::GridFunction target(&target_space);
        mfem::FunctionCoefficient coefficient(sourceFunction);
        source.ProjectCoefficient(coefficient);

        Nexus::FindPointsTransfer zero_transfer(
            Nexus::ConservationMode::None, Nexus::OutsidePolicy::Zero);
        zero_transfer.setup(source_space, target_space);
        zero_transfer.apply(source, target);
        const auto diagnostics = zero_transfer.diagnostics();
        const double zero_norm = target.Norml2();

        Nexus::FindPointsTransfer constant_transfer(
            Nexus::ConservationMode::None, Nexus::OutsidePolicy::Constant, 7.0);
        constant_transfer.setup(source_space, target_space);
        constant_transfer.apply(source, target);
        const double constant_norm = target.Norml2();

        bool error_rejected = false;
        try {
            Nexus::FindPointsTransfer error_transfer;
            error_transfer.setup(source_space, target_space);
        } catch (const std::exception&) {
            error_rejected = true;
        }
        bool conservation_rejected = false;
        try {
            Nexus::FindPointsTransfer conservative_transfer(
                Nexus::ConservationMode::GlobalIntegral, Nexus::OutsidePolicy::Zero);
            conservative_transfer.setup(source_space, target_space);
        } catch (const std::exception&) {
            conservation_rejected = true;
        }

        const double coverage = diagnostics.at("coverage_fraction");
        const bool accepted = diagnostics.at("outside_points") > 0.0 &&
                              diagnostics.at("boundary_points") > 0.0 &&
                              coverage > 0.0 && coverage < 1.0 &&
                              std::isfinite(zero_norm) && constant_norm > zero_norm &&
                              error_rejected && conservation_rejected;
        std::cout.precision(17);
        std::cout << "device=" << device
                  << " found=" << diagnostics.at("found_points")
                  << " boundary=" << diagnostics.at("boundary_points")
                  << " outside=" << diagnostics.at("outside_points")
                  << " coverage=" << coverage
                  << " zero_norm=" << zero_norm
                  << " constant_norm=" << constant_norm
                  << " error_rejected=" << error_rejected
                  << " conservation_rejected=" << conservation_rejected << std::endl;
        return accepted ? 0 : 2;
    } catch (const std::exception& error) {
        std::cerr << "[Fatal] " << error.what() << std::endl;
        return 1;
    }
}
