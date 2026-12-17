#include "nexus/coupling/transfer_operator.hpp"
#include "nexus/diagnostics/domain_integral.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include "mfem.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

double sourceFunction(const mfem::Vector& x)
{
    return 1.0 + x[0] * x[0] + 0.25 * x[1];
}

} // namespace

int main(int argc, char* argv[])
{
    try {
        std::string device = "cpu";
        if (argc == 3 && std::string(argv[1]) == "--device") { device = argv[2]; }
        else if (argc != 1) { throw std::runtime_error("Usage: transfer_global_integral_mpi [--device cpu|cuda]"); }

        Nexus::RuntimeContext runtime(argc, argv, device,
                                      device == "cpu" ? "exclusive" : "round_robin_shared");
        mfem::Mesh serial_mesh = mfem::Mesh::MakeCartesian2D(
            7, 5, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        mfem::ParMesh mesh(runtime.communicator(), serial_mesh);
        mfem::H1_FECollection source_collection(2, 2);
        mfem::H1_FECollection target_collection(1, 2);
        mfem::ParFiniteElementSpace source_space(&mesh, &source_collection);
        mfem::ParFiniteElementSpace target_space(&mesh, &target_collection);
        mfem::ParGridFunction source(&source_space);
        mfem::ParGridFunction target(&target_space);
        mfem::FunctionCoefficient coefficient(sourceFunction);
        source.ProjectCoefficient(coefficient);
        target = 0.0;

        Nexus::SameTopologyTransfer transfer(Nexus::ConservationMode::GlobalIntegral);
        transfer.setup(source_space, target_space);
        transfer.apply(source, target);
        const double source_integral = Nexus::domainIntegral(source);
        const double target_integral = Nexus::domainIntegral(target);
        const double error = std::abs(target_integral - source_integral) /
                             (std::abs(source_integral) + 1.0e-30);

        bool mixed_rejected = false;
        try {
            mfem::FiniteElementSpace serial_space(&serial_mesh, &target_collection);
            Nexus::SameTopologyTransfer invalid;
            invalid.setup(serial_space, target_space);
        } catch (const std::exception&) {
            mixed_rejected = true;
        }
        const bool accepted = runtime.allTrue(error < 1.0e-12 && mixed_rejected);
        if (runtime.isRoot()) {
            std::cout.precision(17);
            std::cout << "mpi_size=" << runtime.size()
                      << " source_integral=" << source_integral
                      << " target_integral=" << target_integral
                      << " conservation_error=" << error
                      << " mixed_distribution_rejected=" << mixed_rejected << std::endl;
        }
        return accepted ? 0 : 2;
    } catch (const std::exception& error) {
        std::cerr << "[Fatal] " << error.what() << std::endl;
        return 1;
    }
}
