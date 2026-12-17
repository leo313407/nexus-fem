#include "nexus/config/case_loader.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/linear_algebra/block_operator_graph.hpp"
#include "nexus/solver/krylov_solver_factory.hpp"
#include "nexus/registry/component_registry.hpp"

#include <iostream>
#include <stdexcept>

namespace Nexus {
void registerPorousFlowModule(ComponentRegistry& registry);
}

namespace {

template <typename Function>
bool throws(Function&& function)
{
    try { function(); }
    catch (const std::exception&) { return true; }
    return false;
}

Nexus::KernelConfig mass(const std::string& field)
{
    Nexus::KernelConfig result;
    result.type = "vector_mass";
    result.trial_field = field;
    result.test_field = field;
    result.coefficient.type = "constant";
    result.coefficient.value = 1.0;
    result.parameters.emplace("trial_field", field);
    result.parameters.emplace("test_field", field);
    result.parameters.emplace("coefficient", 1.0);
    result.parameters.emplace("scale", 1.0);
    result.parameters.emplace("transpose", false);
    return result;
}

} // namespace

int main(int argc, char** argv)
{
    if (argc != 2) {
        std::cerr << "usage: block_platform CASE" << std::endl;
        return 2;
    }
    mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(1, 1, mfem::Element::QUADRILATERAL);
    Nexus::Field velocity({"velocity", "mesh", "RT", 1, 1, 0.0}, mesh);
    Nexus::Field pressure({"pressure", "mesh", "L2", 1, 1, 0.0}, mesh);
    Nexus::Field auxiliary({"auxiliary", "mesh", "RT", 0, 1, 0.0}, mesh);
    std::vector<Nexus::Field*> fields{&velocity, &pressure, &auxiliary};
    Nexus::BlockLayout layout(fields);
    Nexus::ComponentRegistry registry;
    // Standard block templates are platform registrations; no physical module needed.
    registry.registerBlockBilinearOperator(
        "nonsymmetric_rt", "RT",
        [](mfem::BilinearForm& form, mfem::Coefficient& coefficient) {
            form.AddDomainIntegrator(new mfem::VectorFEMassIntegrator(coefficient));
        }, false);

    Nexus::SystemConfig config;
    config.name = "three-block";
    config.type = "darcy";
    config.equation.fields = {"velocity", "pressure", "auxiliary"};
    config.equation.kernels.push_back(mass("velocity"));
    Nexus::KernelConfig divergence;
    divergence.type = "divergence";
    divergence.trial_field = "velocity";
    divergence.test_field = "pressure";
    divergence.scale = -1.0;
    divergence.transpose = true;
    divergence.parameters.emplace("trial_field", "velocity");
    divergence.parameters.emplace("test_field", "pressure");
    divergence.parameters.emplace("scale", -1.0);
    divergence.parameters.emplace("transpose", true);
    config.equation.kernels.push_back(divergence);
    config.equation.kernels.push_back(mass("auxiliary"));

    Nexus::BlockOperatorGraph graph(config, fields, layout, registry);
    bool ok = layout.blocks() == 3 && layout.index("pressure") == 1 &&
              layout.localOffsets()[3] == velocity.space().GetVSize() +
                  pressure.space().GetVSize() + auxiliary.space().GetVSize() &&
              graph.nonzeroBlocks() == 4 && graph.symmetric() &&
              graph.hasBlock(0, 1) && graph.hasBlock(1, 0) &&
              !graph.hasBlock(1, 1) && !graph.hasBlock(0, 2);

    mfem::DenseMatrix M0(velocity.space().GetVSize());
    mfem::DenseMatrix B(pressure.space().GetVSize(), velocity.space().GetVSize());
    mfem::DenseMatrix M2(auxiliary.space().GetVSize());
    M0 = 0.0;
    B = 0.0;
    M2 = 0.0;
    std::map<std::size_t, mfem::Operator*> assembled{{0, &M0}, {1, &B}, {2, &M2}};
    auto op = graph.assemble(layout.localOffsets(), assembled);
    ok = ok && op->op().Height() == layout.localOffsets().Last();

    Nexus::SystemConfig duplicate = config;
    duplicate.equation.kernels.push_back(mass("velocity"));
    ok = ok && throws([&] { Nexus::BlockOperatorGraph g(duplicate, fields, layout, registry); });

    ok = ok && throws([&] {
        std::vector<Nexus::Field*> repeated{&velocity, &pressure, &velocity};
        Nexus::BlockLayout invalid_layout(repeated);
    });

    Nexus::SystemConfig unknown = config;
    unknown.equation.kernels[0].type = "unregistered_block_form";
    ok = ok && throws([&] { Nexus::BlockOperatorGraph g(unknown, fields, layout, registry); });

    Nexus::SystemConfig incompatible = config;
    incompatible.equation.kernels[1].trial_field = "pressure";
    incompatible.equation.kernels[1].test_field = "velocity";
    ok = ok && throws([&] { Nexus::BlockOperatorGraph g(incompatible, fields, layout, registry); });

    Nexus::SystemConfig asymmetric = config;
    asymmetric.equation.kernels[1].transpose = false;
    Nexus::BlockOperatorGraph asymmetric_graph(asymmetric, fields, layout, registry);
    Nexus::SolverConfig minres;
    minres.type = "minres";
    ok = ok && !asymmetric_graph.symmetric() &&
         throws([&] { Nexus::KrylovSolverFactory::create(minres, false, false); });

    Nexus::SystemConfig nonsymmetric_diagonal = config;
    nonsymmetric_diagonal.equation.kernels[0].type = "nonsymmetric_rt";
    Nexus::BlockOperatorGraph nonsymmetric_diagonal_graph(
        nonsymmetric_diagonal, fields, layout, registry);
    ok = ok && !nonsymmetric_diagonal_graph.symmetric();

    mfem::MixedBilinearForm mixed(&velocity.space(), &pressure.space());
    registry.buildMixedOperator("divergence", mixed);
    mixed.Assemble();
    mixed.Finalize();
    ok = ok && mixed.SpMat().Height() == pressure.space().GetVSize() &&
         mixed.SpMat().Width() == velocity.space().GetVSize();

    const auto parsed = Nexus::CaseLoader().load(argv[1]);
    ok = ok && parsed.systems.size() == 1 &&
         parsed.systems[0].solver.preconditioner == "mass_schur_chebyshev" &&
         parsed.systems[0].solver.chebyshev_order == 3;

    std::cout << "block_platform blocks=" << layout.blocks()
              << " nonzero=" << graph.nonzeroBlocks()
              << " symmetric=" << graph.symmetric()
              << " mixed_registry=1 validation=" << ok << std::endl;
    return ok ? 0 : 1;
}
