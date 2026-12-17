#include "nexus/coupling/transfer_operator.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include "mfem.hpp"

#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace {

double quadratic(const mfem::Vector& x)
{
    return 1.0 + x[0] * x[0] + 0.5 * x[1] * x[1];
}

double integral(const mfem::GridFunction& field)
{
    mfem::ConstantCoefficient one(1.0);
    auto* space = const_cast<mfem::FiniteElementSpace*>(field.FESpace());
    mfem::LinearForm weights(space);
    weights.AddDomainIntegrator(new mfem::DomainLFIntegrator(one));
    weights.Assemble();
    return weights * field;
}

} // namespace

int main(int argc, char* argv[])
{
    try {
        std::string device = "cpu";
        std::string conservation = "none";
        for (int i = 1; i < argc; ++i) {
            const std::string argument = argv[i];
            if (argument == "--device" && i + 1 < argc) { device = argv[++i]; }
            else if (argument == "--conservation" && i + 1 < argc) { conservation = argv[++i]; }
            else { throw std::runtime_error("Usage: transfer_nonmatching [--device cpu|cuda] [--conservation none|global_integral]"); }
        }
        Nexus::RuntimeContext runtime(argc, argv, device);
        mfem::Mesh source_mesh = mfem::Mesh::MakeCartesian2D(
            5, 7, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        mfem::Mesh target_mesh = mfem::Mesh::MakeCartesian2D(
            8, 6, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
        mfem::H1_FECollection source_collection(2, 2);
        mfem::H1_FECollection target_collection(1, 2);
        mfem::FiniteElementSpace source_space(&source_mesh, &source_collection);
        mfem::FiniteElementSpace target_space(&target_mesh, &target_collection);
        mfem::GridFunction source(&source_space);
        mfem::GridFunction target(&target_space);
        mfem::FunctionCoefficient exact(quadratic);
        source.ProjectCoefficient(exact);
        target = 0.0;

        const Nexus::ConservationMode mode = conservation == "global_integral"
            ? Nexus::ConservationMode::GlobalIntegral : Nexus::ConservationMode::None;
        Nexus::FindPointsTransfer transfer(mode);
        transfer.setup(source_space, target_space);
        transfer.apply(source, target);

        const double source_integral = integral(source);
        const double target_integral = integral(target);
        const double conservation_error = std::abs(target_integral - source_integral) /
                                          std::abs(source_integral);
        const double l2_error = target.ComputeL2Error(exact);
        std::cout.precision(17);
        std::cout << "device=" << device << " conservation=" << conservation
                  << " source_integral=" << source_integral
                  << " target_integral=" << target_integral
                  << " conservation_error=" << conservation_error
                  << " l2_error=" << l2_error
                  << " target_norm=" << target.Norml2() << std::endl;
        if (!std::isfinite(l2_error) || l2_error > 2.0e-2) { return 2; }
        if (mode == Nexus::ConservationMode::GlobalIntegral && conservation_error > 1.0e-12) { return 3; }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "[Fatal] " << error.what() << std::endl;
        return 1;
    }
}
