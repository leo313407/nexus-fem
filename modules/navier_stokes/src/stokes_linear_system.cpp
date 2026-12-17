#include <tuple>
#include "nexus/navier_stokes/stokes_linear_system.hpp"
#include "nexus/config/system_settings.hpp"

#include "nexus/compat/hypre_compat.hpp"
#include "nexus/discretization/block_assembly_factory.hpp"
#include "nexus/solver/krylov_solver_factory.hpp"
#include "nexus/solver/pressure_solver_service.hpp"
#include "nexus/registry/component_registry.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

namespace Nexus {
namespace {

double manufacturedPressure(const mfem::Vector& x)
{
    return std::sin(M_PI * x[0]) * std::cos(M_PI * x[1]);
}

void manufacturedVelocity(const mfem::Vector& x, mfem::Vector& value)
{
    value[0] = std::sin(M_PI * x[0]) * std::sin(M_PI * x[1]);
    value[1] = std::sin(2.0 * M_PI * x[0]) * std::sin(M_PI * x[1]);
}

double massWeightedMean(mfem::Operator& mass, const mfem::Vector& value,
                        const mfem::Vector& one)
{
    mfem::Vector weighted(value.Size());
    mass.Mult(value, weighted);
    mfem::Vector mass_one(one.Size());
    mass.Mult(one, mass_one);
    return mfem::InnerProduct(one, weighted) / mfem::InnerProduct(one, mass_one);
}

std::size_t stokesKernelIndex(const SystemConfig& config, const std::string& type)
{
    for (std::size_t i = 0; i < config.equation.kernels.size(); ++i) {
        if (config.equation.kernels[i].type == type) { return i; }
    }
    throw std::runtime_error("Stokes kernel is missing: " + type);
}

mfem::Array<int> stokesEssentialMarker(const SystemConfig& config, const mfem::Mesh& mesh)
{
    mfem::Array<int> marker(mesh.bdr_attributes.Max());
    marker = 0;
    for (const auto& boundary : config.equation.boundary_conditions) {
        if (boundary.type != "velocity_dirichlet") { continue; }
        if (boundary.attributes.empty()) { marker = 1; continue; }
        for (const int attribute : boundary.attributes) {
            if (attribute < 1 || attribute > marker.Size()) {
                throw std::runtime_error("Stokes boundary attribute is out of range");
            }
            marker[attribute - 1] = 1;
        }
    }
    return marker;
}

class StokesProductionPreconditioner {
public:
    class MassWeightedQuotientInverse final : public mfem::Solver {
    public:
        MassWeightedQuotientInverse(mfem::Operator& mass, mfem::Solver& inverse)
            : mfem::Solver(mass.Height()), inverse_(inverse), one_(mass.Height()),
              mass_one_(mass.Height()), projected_input_(mass.Height())
        {
            one_ = 1.0;
            mass.Mult(one_, mass_one_);
            volume_ = mfem::InnerProduct(mass_one_, one_);
            if (!(volume_ > 0.0)) {
                throw std::runtime_error("Stokes pressure mass has non-positive volume");
            }
        }

        void SetOperator(const mfem::Operator&) override {}

        void Mult(const mfem::Vector& x, mfem::Vector& y) const override
        {
            projected_input_ = x;
            projected_input_.Add(
                -mfem::InnerProduct(one_, projected_input_) / volume_, mass_one_);
            inverse_.Mult(projected_input_, y);
            y.Add(-mfem::InnerProduct(mass_one_, y) / volume_, one_);
        }

    private:
        mfem::Solver& inverse_;
        mfem::Vector one_;
        mfem::Vector mass_one_;
        mutable mfem::Vector projected_input_;
        double volume_ = 0.0;
    };

    StokesProductionPreconditioner(const mfem::Array<int>& offsets,
                                   mfem::SparseMatrix& velocity_diffusion,
                                   mfem::Operator& pressure_mass,
                                   const mfem::Vector& pressure_mass_diagonal,
                                   int pressure_chebyshev_order,
                                   int velocity_dimension,
                                   bool velocity_ordering_bynodes)
    {
        if (!velocity_ordering_bynodes ||
            velocity_diffusion.Height() % velocity_dimension != 0) {
            throw std::runtime_error(
                "Stokes component AMG requires contiguous byNODES velocity ordering");
        }
        const int component_size = velocity_diffusion.Height() / velocity_dimension;
        velocity_component_offsets_.SetSize(velocity_dimension + 1);
        for (int component = 0; component <= velocity_dimension; ++component) {
            velocity_component_offsets_[component] = component * component_size;
        }
        velocity_component_amg_ =
            std::make_unique<mfem::BlockDiagonalPreconditioner>(
                velocity_component_offsets_);
        velocity_row_starts_.resize(velocity_dimension);
        velocity_blocks_.resize(velocity_dimension);
        velocity_hypre_blocks_.resize(velocity_dimension);
        velocity_amg_blocks_.resize(velocity_dimension);
        mfem::Array2D<mfem::SparseMatrix*> component_blocks(
            velocity_dimension, velocity_dimension);
        velocity_diffusion.GetBlocks(component_blocks);
        for (int component = 0; component < velocity_dimension; ++component) {
            velocity_blocks_[component].reset(
                component_blocks(component, component));
            component_blocks(component, component) = nullptr;
            velocity_row_starts_[component][0] = 0;
            velocity_row_starts_[component][1] = component_size;
            velocity_hypre_blocks_[component] =
                std::make_unique<mfem::HypreParMatrix>(
                    MPI_COMM_SELF, component_size,
                    velocity_row_starts_[component].data(),
                    velocity_blocks_[component].get());
            velocity_amg_blocks_[component] = HypreCompatibility::createBoomerAmg(
                *velocity_hypre_blocks_[component]);
            auto* component_amg = dynamic_cast<mfem::HypreBoomerAMG*>(
                velocity_amg_blocks_[component].get());
            if (!component_amg) {
                throw std::runtime_error(
                    "Stokes velocity component factory returned a non-BoomerAMG solver");
            }
            component_amg->SetMaxIter(8);
            velocity_component_amg_->SetDiagonalBlock(
                component, velocity_amg_blocks_[component].get());
        }
        for (int row = 0; row < velocity_dimension; ++row) {
            for (int column = 0; column < velocity_dimension; ++column) {
                delete component_blocks(row, column);
            }
        }

        mfem::Array<int> empty;
        pressure_mass_inverse_ =
            std::make_unique<mfem::OperatorChebyshevSmoother>(
                pressure_mass, pressure_mass_diagonal, empty,
                pressure_chebyshev_order, MPI_COMM_SELF);
        pressure_mass_inverse_->iterative_mode = false;
        pressure_quotient_inverse_ =
            std::make_unique<MassWeightedQuotientInverse>(
                pressure_mass, *pressure_mass_inverse_);

        block_ = std::make_unique<mfem::BlockDiagonalPreconditioner>(offsets);
        block_->SetDiagonalBlock(0, velocity_component_amg_.get());
        block_->SetDiagonalBlock(1, pressure_quotient_inverse_.get());
    }

    mfem::BlockDiagonalPreconditioner& op() { return *block_; }
    mfem::Solver& velocityAmg() { return *velocity_component_amg_; }

    static const char* name()
    {
        return "velocity_diffusion_component_boomeramg8_pressure_mass_quotient_chebyshev5";
    }

private:
    mfem::Array<int> velocity_component_offsets_;
    std::vector<std::array<HYPRE_BigInt, 2>> velocity_row_starts_;
    std::vector<std::unique_ptr<mfem::SparseMatrix>> velocity_blocks_;
    std::vector<std::unique_ptr<mfem::HypreParMatrix>> velocity_hypre_blocks_;
    std::vector<std::unique_ptr<mfem::Solver>> velocity_amg_blocks_;
    std::unique_ptr<mfem::BlockDiagonalPreconditioner> velocity_component_amg_;
    std::unique_ptr<mfem::Solver> pressure_mass_inverse_;
    std::unique_ptr<MassWeightedQuotientInverse> pressure_quotient_inverse_;
    std::unique_ptr<mfem::BlockDiagonalPreconditioner> block_;
};

} // namespace

StokesLinearSystem::StokesLinearSystem(SystemConfig config, FieldRegistry& registry,
                                       RuntimeContext& runtime, ComponentRegistry& components)
    : BlockLinearSystem(std::move(config), registry, runtime, components)
{
    actual_preconditioner_ = StokesProductionPreconditioner::name();
    validate();
}

void StokesLinearSystem::validate() const
{
    if (fields_.size() != 2 || fields_[0]->descriptor().family != "H1" ||
        fields_[1]->descriptor().family != "H1" ||
        fields_[0]->descriptor().components != fields_[0]->space().GetMesh()->Dimension() ||
        fields_[1]->descriptor().components != 1 || fields_[0]->isParallel() || fields_[1]->isParallel() ||
        fields_[0]->space().GetMesh() != fields_[1]->space().GetMesh()) {
        throw std::runtime_error("Stokes requires serial vector H1 velocity and scalar H1 pressure on one mesh");
    }
    if (fields_[0]->descriptor().order != 2 || fields_[1]->descriptor().order != 1) {
        throw std::runtime_error(
            "Stokes qualification requires the stable Q2 velocity / Q1 pressure pair");
    }
    if (config_.solver.type != "minres" || !graph_.symmetric()) {
        throw std::runtime_error("Stokes reference requires a symmetric graph and MINRES");
    }
    bool diffusion = false, divergence = false, vector_source = false, scalar_source = false;
    for (const auto& op : config_.equation.kernels) {
        components_.requireKernel(op.type);
        if (op.type == "vector_diffusion") { diffusion = true; }
        else if (op.type == "h1_divergence") { divergence = op.transpose; }
        else if (op.type == "h1_vector_source") { vector_source = true; }
        else if (op.type == "h1_scalar_source") { scalar_source = true; }
        else { throw std::runtime_error("Unsupported Stokes kernel: " + op.type); }
    }
    if (!diffusion || !divergence || !vector_source || !scalar_source) {
        throw std::runtime_error("Stokes requires diffusion, divergence, and two source descriptors");
    }
}

std::unique_ptr<StateSnapshot> StokesLinearSystem::checkpointState(){auto saved=std::make_tuple(block_residual_norm_,divergence_residual_norm_,velocity_amg_cg_iterations_,velocity_amg_cg_residual_norm_,pressure_mass_chebyshev_order_,manufactured_velocity_norm_,manufactured_pressure_norm_,velocity_rhs_norm_,pressure_rhs_norm_,velocity_relative_error_,pressure_quotient_relative_error_,pressure_mass_weighted_mean_,pressure_policy_unchanged_,velocity_auxiliary_assembled_);return stateSnapshot([this,saved]{std::tie(block_residual_norm_,divergence_residual_norm_,velocity_amg_cg_iterations_,velocity_amg_cg_residual_norm_,pressure_mass_chebyshev_order_,manufactured_velocity_norm_,manufactured_pressure_norm_,velocity_rhs_norm_,pressure_rhs_norm_,velocity_relative_error_,pressure_quotient_relative_error_,pressure_mass_weighted_mean_,pressure_policy_unchanged_,velocity_auxiliary_assembled_)=saved;});}
bool StokesLinearSystem::solve()
{
    HyprePolicyGuard policy_guard("stokes block solve");
    using Clock = std::chrono::steady_clock;
    const auto assembly_start = Clock::now();
    auto& velocity_space = fields_[0]->space();
    auto& pressure_space = fields_[1]->space();
    const auto& offsets = layout_.localOffsets();
    mfem::BlockVector solution(offsets, runtime_.memoryType());
    mfem::BlockVector rhs(offsets, runtime_.memoryType());
    solution = 0.0;
    rhs = 0.0;

    const auto marker = stokesEssentialMarker(config_, *velocity_space.GetMesh());
    mfem::Array<int> essential;
    velocity_space.GetEssentialTrueDofs(marker, essential);
    mfem::Vector boundary_value(velocity_space.GetVDim());
    boundary_value = 0.0;
    mfem::VectorConstantCoefficient zero_velocity(boundary_value);
    fields_[0]->solution().ProjectBdrCoefficient(zero_velocity, marker);

    mfem::LinearForm velocity_rhs(&velocity_space);
    velocity_rhs = 0.0;
    velocity_rhs.Assemble();
    mfem::LinearForm pressure_rhs(&pressure_space);
    pressure_rhs = 0.0;
    pressure_rhs.Assemble();

    double viscosity = systemReal(config_, "viscosity", 1.0);
    mfem::ConstantCoefficient viscosity_coefficient(viscosity);
    mfem::BilinearForm velocity_operator(&velocity_space);
    mfem::MixedBilinearForm divergence(&velocity_space, &pressure_space);
    BlockAssemblyFactory::assembleBilinear(velocity_operator, components_, "vector_diffusion",
                                           viscosity_coefficient, actual_assembly_, false);
    BlockAssemblyFactory::assembleMixed(divergence, components_, "h1_divergence",
                                        actual_assembly_, false);

    mfem::OperatorPtr constrained_velocity, constrained_divergence;
    std::map<std::size_t, mfem::Operator*> primary;
    if (actual_assembly_ == "full") {
        velocity_operator.EliminateEssentialBC(marker, fields_[0]->solution(), velocity_rhs);
        divergence.EliminateTrialEssentialBC(marker);
        velocity_operator.Finalize();
        divergence.Finalize();
        primary[stokesKernelIndex(config_, "vector_diffusion")] = &velocity_operator.SpMat();
        primary[stokesKernelIndex(config_, "h1_divergence")] = &divergence.SpMat();
    } else {
        mfem::Array<int> empty;
        velocity_operator.FormSystemMatrix(essential, constrained_velocity);
        divergence.FormRectangularSystemMatrix(essential, empty, constrained_divergence);
        primary[stokesKernelIndex(config_, "vector_diffusion")] = constrained_velocity.Ptr();
        primary[stokesKernelIndex(config_, "h1_divergence")] = constrained_divergence.Ptr();
        velocity_rhs.SetSubVector(essential, 0.0);
    }
    rhs.GetBlock(0) = velocity_rhs;
    rhs.GetBlock(0).SyncAliasMemory(rhs);
    rhs.GetBlock(1) = pressure_rhs;
    rhs.GetBlock(1).SyncAliasMemory(rhs);
    auto assembled = graph_.assemble(offsets, primary);

    mfem::BilinearForm pressure_mass(&pressure_space);
    pressure_mass.SetAssemblyLevel(actual_assembly_ == "partial"
        ? mfem::AssemblyLevel::PARTIAL : mfem::AssemblyLevel::FULL);
    pressure_mass.AddDomainIntegrator(new mfem::MassIntegrator);
    pressure_mass.Assemble();
    if (actual_assembly_ == "full") { pressure_mass.Finalize(); }

    mfem::VectorFunctionCoefficient velocity_coefficient(
        velocity_space.GetVDim(), manufacturedVelocity);
    mfem::FunctionCoefficient pressure_coefficient(manufacturedPressure);
    mfem::GridFunction manufactured_velocity(&velocity_space);
    mfem::GridFunction manufactured_pressure(&pressure_space);
    manufactured_velocity.ProjectCoefficient(velocity_coefficient);
    manufactured_velocity.SetSubVector(essential, 0.0);
    manufactured_pressure.ProjectCoefficient(pressure_coefficient);
    mfem::Vector pressure_one(pressure_space.GetVSize());
    pressure_one = 1.0;
    manufactured_pressure.Add(
        -massWeightedMean(pressure_mass, manufactured_pressure, pressure_one),
        pressure_one);

    mfem::BlockVector manufactured_solution(offsets, runtime_.memoryType());
    manufactured_solution.GetBlock(0) = manufactured_velocity;
    manufactured_solution.GetBlock(0).SyncAliasMemory(manufactured_solution);
    manufactured_solution.GetBlock(1) = manufactured_pressure;
    manufactured_solution.GetBlock(1).SyncAliasMemory(manufactured_solution);
    manufactured_solution.SyncFromBlocks();
    assembled->op().Mult(manufactured_solution, rhs);
    rhs.SyncToBlocks();
    manufactured_velocity_norm_ = manufactured_solution.GetBlock(0).Norml2();
    manufactured_pressure_norm_ = manufactured_solution.GetBlock(1).Norml2();
    velocity_rhs_norm_ = rhs.GetBlock(0).Norml2();
    pressure_rhs_norm_ = rhs.GetBlock(1).Norml2();

    // Vector diffusion is block diagonal by component in the current byNODES
    // H1 ordering. PA keeps its matrix-free outer apply and assembles the same
    // constrained Q2 diffusion form only for the component AMG blocks.
    std::unique_ptr<mfem::BilinearForm> auxiliary_velocity;
    mfem::SparseMatrix* velocity_preconditioner_operator = nullptr;
    if (actual_assembly_ == "partial") {
        auxiliary_velocity = std::make_unique<mfem::BilinearForm>(&velocity_space);
        BlockAssemblyFactory::assembleBilinear(
            *auxiliary_velocity, components_, "vector_diffusion",
            viscosity_coefficient, "full", false);
        mfem::LinearForm auxiliary_rhs(&velocity_space);
        auxiliary_rhs = 0.0;
        auxiliary_rhs.Assemble();
        auxiliary_velocity->EliminateEssentialBC(
            marker, fields_[0]->solution(), auxiliary_rhs);
        auxiliary_velocity->Finalize();
        velocity_preconditioner_operator = &auxiliary_velocity->SpMat();
        velocity_auxiliary_assembled_ = true;
    } else {
        velocity_preconditioner_operator = &velocity_operator.SpMat();
        velocity_auxiliary_assembled_ = false;
    }

    // The pressure block is a fixed linear polynomial inverse of the H1 mass
    // operator. In PA the polynomial applies the PA/device mass operator.
    mfem::Vector pressure_mass_diagonal(pressure_space.GetVSize());
    pressure_mass.AssembleDiagonal(pressure_mass_diagonal);
    constexpr int pressure_chebyshev_order = 5;
    StokesProductionPreconditioner preconditioner(
        offsets, *velocity_preconditioner_operator, pressure_mass,
        pressure_mass_diagonal, pressure_chebyshev_order,
        velocity_space.GetVDim(),
        velocity_space.GetOrdering() == mfem::Ordering::byNODES);
    actual_preconditioner_ = StokesProductionPreconditioner::name();
    pressure_mass_chebyshev_order_ = pressure_chebyshev_order;

    mfem::CGSolver velocity_diagnostic(MPI_COMM_SELF);
    velocity_diagnostic.SetOperator(
        *primary.at(stokesKernelIndex(config_, "vector_diffusion")));
    velocity_diagnostic.SetPreconditioner(preconditioner.velocityAmg());
    velocity_diagnostic.SetRelTol(1.0e-10);
    velocity_diagnostic.SetAbsTol(1.0e-14);
    velocity_diagnostic.SetMaxIter(200);
    velocity_diagnostic.SetPrintLevel(0);
    mfem::Vector velocity_diagnostic_solution(velocity_rhs.Size());
    velocity_diagnostic_solution = 0.0;
    mfem::Vector velocity_diagnostic_rhs(velocity_space.GetVSize());
    primary.at(stokesKernelIndex(config_, "vector_diffusion"))->Mult(
        manufactured_solution.GetBlock(0), velocity_diagnostic_rhs);
    velocity_diagnostic.Mult(velocity_diagnostic_rhs, velocity_diagnostic_solution);
    if (!velocity_diagnostic.GetConverged()) {
        throw std::runtime_error("Stokes velocity AMG diagnostic CG did not converge");
    }
    velocity_amg_cg_iterations_ = velocity_diagnostic.GetNumIterations();
    mfem::Vector velocity_diagnostic_residual(velocity_rhs.Size());
    primary.at(stokesKernelIndex(config_, "vector_diffusion"))->Mult(
        velocity_diagnostic_solution, velocity_diagnostic_residual);
    velocity_diagnostic_residual -= velocity_diagnostic_rhs;
    velocity_amg_cg_residual_norm_ = velocity_diagnostic_residual.Norml2();
    statistics_.assembly_seconds += std::chrono::duration<double>(Clock::now() - assembly_start).count();

    auto solver = KrylovSolverFactory::create(config_.solver, false, graph_.symmetric());
    solver->SetOperator(assembled->op());
    solver->SetPreconditioner(preconditioner.op());
    const auto solve_start = Clock::now();
    solver->Mult(rhs, solution);
    statistics_.solve_seconds += std::chrono::duration<double>(Clock::now() - solve_start).count();
    statistics_.calls++;
    statistics_.iterations += solver->GetNumIterations();
    statistics_.converged = solver->GetConverged();
    statistics_.final_norm = solver->GetFinalNorm();
    pressure_policy_unchanged_ = policy_guard.unchanged();
    policy_guard.verify();
    solution.SyncToBlocks();
    solution.GetBlock(1).Add(
        -massWeightedMean(pressure_mass, solution.GetBlock(1), pressure_one),
        pressure_one);
    pressure_mass_weighted_mean_ =
        massWeightedMean(pressure_mass, solution.GetBlock(1), pressure_one);
    mfem::Vector velocity_error(solution.GetBlock(0));
    velocity_error -= manufactured_solution.GetBlock(0);
    velocity_relative_error_ = velocity_error.Norml2() / manufactured_velocity_norm_;
    mfem::Vector pressure_error(solution.GetBlock(1));
    pressure_error -= manufactured_solution.GetBlock(1);
    pressure_quotient_relative_error_ = pressure_error.Norml2() / manufactured_pressure_norm_;
    fields_[0]->solution() = solution.GetBlock(0);
    fields_[1]->solution() = solution.GetBlock(1);
    mfem::Vector residual(assembled->op().Height());
    assembled->op().Mult(solution, residual);
    residual -= rhs;
    mfem::BlockVector block_residual(residual, offsets);
    block_residual_norm_ = residual.Norml2();
    divergence_residual_norm_ = block_residual.GetBlock(1).Norml2();
    if (runtime_.isRoot()) {
        std::cout << "Stokes block graph=" << graph_.describe() << ", iterations="
                  << solver->GetNumIterations() << ", residual=" << block_residual_norm_ << std::endl;
    }
    return statistics_.converged;
}

std::map<std::string, double> StokesLinearSystem::diagnostics() const
{
    auto result = PressureSolverService::metrics(
        {"stokes", "pressure_mass", false, false, false},
        pressure_policy_unchanged_);
    result.insert({{"block_count", 2.0}, {"block_nonzero_count", static_cast<double>(graph_.nonzeroBlocks())},
            {"block_graph_symmetric", graph_.symmetric() ? 1.0 : 0.0},
            {"block_residual_norm", block_residual_norm_},
            {"divergence_residual_norm", divergence_residual_norm_},
            {"stokes_velocity_amg_implemented", 1.0},
            {"stokes_velocity_amg_applied", 1.0},
            {"stokes_velocity_amg_vcycles", 8.0},
            {"stokes_velocity_amg_component_blocks", static_cast<double>(fields_[0]->space().GetVDim())},
            {"stokes_velocity_auxiliary_assembled", velocity_auxiliary_assembled_ ? 1.0 : 0.0},
            {"stokes_velocity_amg_cg_iterations", velocity_amg_cg_iterations_},
            {"stokes_velocity_amg_cg_residual_norm", velocity_amg_cg_residual_norm_},
            {"stokes_velocity_amg_diagnostic_solve", 1.0},
            {"stokes_velocity_family_h1", 1.0},
            {"stokes_velocity_order", static_cast<double>(fields_[0]->descriptor().order)},
            {"stokes_velocity_dofs", static_cast<double>(fields_[0]->space().GetVSize())},
            {"stokes_pressure_family_h1", 1.0},
            {"stokes_pressure_order", static_cast<double>(fields_[1]->descriptor().order)},
            {"stokes_pressure_dofs", static_cast<double>(fields_[1]->space().GetVSize())},
            {"stokes_cell_count", static_cast<double>(fields_[0]->space().GetMesh()->GetNE())},
            {"stokes_cells_per_direction", std::sqrt(static_cast<double>(
                fields_[0]->space().GetMesh()->GetNE()))},
            {"stokes_quotient_mass_weighted_mean_zero", 1.0},
            {"stokes_constant_pressure_nullspace", 1.0},
            {"stokes_rhs_manufactured_nonzero_velocity_pressure", 1.0},
            {"stokes_manufactured_velocity_norm", manufactured_velocity_norm_},
            {"stokes_manufactured_pressure_norm", manufactured_pressure_norm_},
            {"stokes_velocity_rhs_norm", velocity_rhs_norm_},
            {"stokes_pressure_rhs_norm", pressure_rhs_norm_},
            {"stokes_velocity_relative_error", velocity_relative_error_},
            {"stokes_pressure_quotient_relative_error", pressure_quotient_relative_error_},
            {"stokes_pressure_mass_weighted_mean", pressure_mass_weighted_mean_},
            {"stokes_primary_velocity_diffusion", 1.0},
            {"stokes_primary_divergence", 1.0},
            {"stokes_auxiliary_velocity_same_q2_diffusion", 1.0},
            {"stokes_auxiliary_pressure_same_q1_mass", 1.0},
            {"stokes_pressure_mass_operator", 1.0},
            {"stokes_pressure_mass_chebyshev_inverse", 1.0},
            {"stokes_pressure_mass_chebyshev_order", pressure_mass_chebyshev_order_},
            {"stokes_pressure_mass_quotient_projection_applied", 1.0},
            {"stokes_pressure_auxiliary_assembled", 0.0},
            {"stokes_primary_operator_partial_apply", actual_assembly_ == "partial" ? 1.0 : 0.0},
            {"stokes_pressure_lor_applicable", 0.0},
            {"stokes_velocity_lor_implemented", 0.0},
            {"stokes_pressure_amg_implemented", 0.0},
            {"second_block_consumer", 1.0}});
    return result;
}

} // namespace Nexus
