#include "nexus/discretization/assembly_result.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/solver/pressure_solver_service.hpp"
#include "nexus/solver/local_ilu.hpp"

#include <cmath>
#include <stdexcept>

namespace Nexus {

void PressureSolverService::validateCapability(const PressureCapability& capability)
{
    if (capability.consumer.empty() || capability.model.empty()) {
        throw std::runtime_error(
            "Pressure capability requires consumer and mathematical model names");
    }
}

std::map<std::string, double> PressureSolverService::metrics(
    const PressureCapability& capability, bool policy_unchanged)
{
    validateCapability(capability);
    return {{"pressure_policy_guard", policy_unchanged ? 1.0 : 0.0},
            {"pressure_schur_exact", capability.exact_schur ? 1.0 : 0.0},
            {"pressure_lor_applicable", capability.lor_applicable ? 1.0 : 0.0},
            {"pressure_amg_applicable", capability.amg_applicable ? 1.0 : 0.0},
            {"pressure_capability_declared", 1.0}};
}

void PressureSolverService::invertDiagonal(const mfem::Vector& diagonal,
                                           mfem::Vector& inverse)
{
    inverse.SetSize(diagonal.Size());
    const double* values = diagonal.HostRead();
    double* result = inverse.HostWrite();
    for (int i = 0; i < diagonal.Size(); ++i) {
        if (std::abs(values[i]) <= 1.0e-30) {
            throw std::runtime_error("Zero entry in pressure block diagonal");
        }
        result[i] = 1.0 / values[i];
    }
}

std::unique_ptr<PressurePreconditioner> PressureSolverService::createDiagonal(
    const SolverConfig& config, const mfem::Array<int>& offsets,
    mfem::Operator& primary_operator, const mfem::Vector& primary_diagonal,
    const mfem::Vector& schur_diagonal, bool parallel,
    const PressureCapability& capability)
{
    validateCapability(capability);
    auto result = std::make_unique<PressurePreconditioner>();
    const bool chebyshev = config.preconditioner == "mass_schur_chebyshev";
    const auto& empty = result->essential_;
    if (chebyshev) {
        result->primary_diagonal_ = primary_diagonal;
        result->solvers_.push_back(std::make_unique<mfem::OperatorChebyshevSmoother>(
            primary_operator, result->primary_diagonal_, empty, config.chebyshev_order,
            parallel ? MPI_COMM_WORLD : MPI_COMM_SELF));
        result->name_ = "mass_chebyshev_schur_jacobi";
    } else {
        result->solvers_.push_back(
            std::make_unique<mfem::OperatorJacobiSmoother>(primary_diagonal, empty));
        result->name_ = "mass_jacobi_schur_jacobi";
    }
    result->solvers_.push_back(
        std::make_unique<mfem::OperatorJacobiSmoother>(schur_diagonal, empty));
    for (auto& solver : result->solvers_) { solver->iterative_mode = false; }
    result->offsets_=offsets;
    result->op_ = std::make_unique<mfem::BlockDiagonalPreconditioner>(result->offsets_);
    result->op_->SetDiagonalBlock(0, result->solvers_[0].get());
    result->op_->SetDiagonalBlock(1, result->solvers_[1].get());
    return result;
}

std::unique_ptr<PressurePreconditioner> PressureSolverService::createAssembledSchur(
    const SolverConfig& config, AssemblyResult& assembly, Field& velocity, Field& pressure,
    mfem::Coefficient& mass_coefficient, const ComponentRegistry& registry,
    const mfem::Array<int>& essential, double divergence_scale,
    const PressureCapability& capability)
{
    validateCapability(capability);
    if (!velocity.isParallel() || !pressure.isParallel())
        throw std::runtime_error("Assembled Schur AMG requires parallel finite element spaces");
    auto& mass = static_cast<mfem::ParBilinearForm&>(assembly.registeredBilinear(
        velocity, "full", registry, "vector_mass", mass_coefficient));
    auto& divergence = static_cast<mfem::ParMixedBilinearForm&>(assembly.registeredMixed(
        velocity, pressure, "full", registry, "divergence"));
    mass.Finalize(); divergence.Finalize();
    mfem::Array<int> empty;
    auto& M = dynamic_cast<mfem::HypreParMatrix&>(assembly.systemMatrix(mass, essential));
    auto& B = dynamic_cast<mfem::HypreParMatrix&>(
        assembly.rectangularSystemMatrix(divergence, essential, empty));
    mfem::Vector diagonal; M.GetDiag(diagonal);
    auto inverse_mass_Bt = std::unique_ptr<mfem::HypreParMatrix>(B.Transpose());
    inverse_mass_Bt->InvScaleRows(diagonal);
    auto schur = std::unique_ptr<mfem::HypreParMatrix>(mfem::ParMult(&B,inverse_mass_Bt.get()));
    *schur *= divergence_scale * divergence_scale;
    auto& S = static_cast<mfem::HypreParMatrix&>(assembly.ownOperator(std::move(schur)));
    assembly.ownOperator(std::move(inverse_mass_Bt));
    auto result = createParallelFull(config, assembly.layout().trueOffsets(), M, S, capability);
    result->name_ = "pa_hypre_diag_assembled_schur_amg";
    return result;
}

std::unique_ptr<PressurePreconditioner> PressureSolverService::createParallelFull(
    const SolverConfig& config, const mfem::Array<int>& offsets, mfem::HypreParMatrix& primary,
    mfem::HypreParMatrix& schur, const PressureCapability& capability)
{
    validateCapability(capability);
    const bool ilu = config.preconditioner == "local_ilu";
    if (!ilu && !capability.amg_applicable) {
        throw std::runtime_error("AMG is not declared for pressure model " + capability.model);
    }
    HyprePolicyGuard guard(capability.consumer + " pressure solver factory");
    auto result = std::make_unique<PressurePreconditioner>();
    if (ilu) {
        result->solvers_.push_back(std::make_unique<LocalILU>(config.local_ilu, primary,
            capability.consumer + ".primary"));
        result->solvers_.push_back(std::make_unique<LocalILU>(config.local_ilu, schur,
            capability.consumer + ".schur"));
    } else {
        result->solvers_.push_back(std::make_unique<mfem::HypreDiagScale>(primary));
        result->solvers_.push_back(HypreCompatibility::createBoomerAmg(schur,
            config.preconditioner == "mass_schur_amg"));
    }
    result->solvers_[0]->iterative_mode = false;
    result->offsets_=offsets;
    result->op_ = std::make_unique<mfem::BlockDiagonalPreconditioner>(result->offsets_);
    result->op_->SetDiagonalBlock(0, result->solvers_[0].get());
    result->op_->SetDiagonalBlock(1, result->solvers_[1].get());
    result->name_ = ilu ? "mass_ilu_schur_ilu" : config.preconditioner == "mass_schur_amg" ?
        "mass_jacobi_schur_amg_portable" : "hypre_diag_schur_amg";
    guard.verify();
    return result;
}

} // namespace Nexus
