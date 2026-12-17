#include "nexus/runtime/performance.hpp"
#include "nexus/solver/solve_group.hpp"
#include "nexus/solver/krylov_solver_factory.hpp"

#include "nexus/runtime/runtime_context.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace Nexus {
namespace {

class TangentOperator final : public mfem::Operator {
public:
    using Action = std::function<void(const mfem::Vector&, mfem::Vector&)>;

    TangentOperator(int size, const mfem::Array<int>& essential, mfem::MemoryType memory,
                    Action action)
        : mfem::Operator(size), essential_(essential), direction_(size, memory),
          action_(std::move(action))
    {
        direction_.UseDevice(true);
        fixed_.UseDevice(true);
    }

    void Mult(const mfem::Vector& x, mfem::Vector& y) const override
    {
        if (essential_.Size() == 0) { action_(x, y); return; }
        direction_ = x;
        direction_.SetSubVector(essential_, 0.0);
        action_(direction_, y);
        x.GetSubVector(essential_, fixed_);
        y.SetSubVector(essential_, fixed_);
    }

private:
    const mfem::Array<int>& essential_;
    mutable mfem::Vector direction_;
    mutable mfem::Vector fixed_;
    Action action_;
};

// Right scaling is a change of unknown coordinates; left scaling is a
// change of residual units. The physical residual and tangent stay intact.
class DiagonallyScaledOperator final : public mfem::Operator {
public:
    DiagonallyScaledOperator(const mfem::Operator& op,const mfem::Vector& left,const mfem::Vector& right)
        :mfem::Operator(op.Height(),op.Width()),op_(op),left_(left),right_(right) { work_.UseDevice(true); }
    void Mult(const mfem::Vector& x,mfem::Vector& y)const override {work_=x;work_*=right_;op_.Mult(work_,y);y*=left_;}
private:
    const mfem::Operator& op_;const mfem::Vector& left_;const mfem::Vector& right_;mutable mfem::Vector work_;
};
class DiagonallyScaledSolver final : public mfem::Solver {
public:
    DiagonallyScaledSolver(mfem::Solver& op,const mfem::Vector& left,const mfem::Vector& right)
        :mfem::Solver(op.Height()),scaled_(op,left,right) {}
    void SetOperator(const mfem::Operator&)override {}
    void Mult(const mfem::Vector& x,mfem::Vector& y)const override {scaled_.Mult(x,y);}
private:
    DiagonallyScaledOperator scaled_;
};

std::unique_ptr<mfem::IterativeSolver> makeSolver(
    const SolverConfig& config, const RuntimeContext& runtime, bool parallel, bool nonlinear)
{
    if (nonlinear && config.type != "gmres" && config.type != "fgmres") {
        throw std::runtime_error("Newton tangent requires gmres or fgmres");
    }
    return KrylovSolverFactory::create(config, parallel, !nonlinear, runtime.communicator());
}

void recordSolve(const mfem::IterativeSolver& solver, SolveStatistics& statistics)
{
    ++statistics.calls;
    statistics.iterations += solver.GetNumIterations();
    statistics.converged = solver.GetConverged();
    statistics.final_norm = solver.GetFinalNorm();
}

} // namespace

GroupSolveMode groupSolveMode(const std::string& option)
{
    if (option == "auto") { return GroupSolveMode::Auto; }
    if (option == "linear") { return GroupSolveMode::Linear; }
    if (option == "nonlinear") { return GroupSolveMode::Nonlinear; }
    throw std::runtime_error("solve_mode must be auto, linear, or nonlinear");
}

TangentStrategy tangentStrategy(const std::string& option)
{
    if (option == "analytic") { return TangentStrategy::Analytic; }
    if (option == "assembled") { return TangentStrategy::Assembled; }
    if (option == "difference") { return TangentStrategy::Difference; }
    throw std::runtime_error("tangent must be analytic, assembled, or difference");
}

ForcingTermStrategy forcingTermStrategy(const std::string& option)
{
    if (option == "constant") { return ForcingTermStrategy::Constant; }
    if (option == "eisenstat_walker") { return ForcingTermStrategy::EisenstatWalker; }
    throw std::runtime_error("forcing_term must be constant or eisenstat_walker");
}

SolveGroup::SolveGroup(const BlockLayout& layout, RuntimeContext& runtime)
    : layout_(layout), runtime_(runtime)
{}

GroupSolveMode SolveGroup::resolve(GroupSolveMode requested,
                                  const std::vector<EquationDependency>& dependencies) const
{
    for (const auto& dependency : dependencies) {
        const auto& fields = layout_.fieldNames();
        if (dependency.nonlinear && !dependency.lagged &&
            std::find(fields.begin(), fields.end(), dependency.field) != fields.end()) {
            if (requested == GroupSolveMode::Linear) {
                throw std::runtime_error("solve_mode=linear conflicts with equation term " +
                                         dependency.term + " depending on " + dependency.field);
            }
            return GroupSolveMode::Nonlinear;
        }
    }
    return requested == GroupSolveMode::Auto ? GroupSolveMode::Linear : requested;
}

bool SolveGroup::solveLinear(mfem::Operator& op, const mfem::Vector& rhs,
                             mfem::Solver* preconditioner, const SolverConfig& options,
                             mfem::Vector& state, SolveStatistics& statistics) const
{
    auto solver = makeSolver(options, runtime_, layout_.parallel(), false);
    std::unique_ptr<PerformanceOperator> measured_pc;
    if(preconditioner){if(Performance::enabled()){measured_pc=std::make_unique<PerformanceOperator>(*preconditioner,"linear.preconditioner_apply");solver->SetPreconditioner(*measured_pc);}else solver->SetPreconditioner(*preconditioner);}
    solver->SetOperator(op);
    const auto start = std::chrono::steady_clock::now();
    solver->Mult(rhs, state);
    statistics.solve_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    recordSolve(*solver, statistics);
    return runtime_.allTrue(statistics.converged);
}

bool SolveGroup::solveNewton(GroupLinearization& equation, const mfem::Array<int>& essential,
                             const mfem::Vector& prescribed_state, const SolverConfig& linear_options,
                             const NewtonOptions& options, mfem::Vector& state,
                             SolveStatistics& linear_statistics, NewtonStatistics& statistics) const
{
    const auto& offsets = layout_.algebraOffsets();
    const int size = offsets.Last();
    if (state.Size() != size || prescribed_state.Size() != size ||
        options.preconditioner_interval < 1 || options.max_iterations < 1 ||
        options.max_backtracks < 0 || options.print_level < 0 || options.print_level > 1 || !std::isfinite(options.absolute_tolerance) ||
        options.absolute_tolerance <= 0.0 || !std::isfinite(options.relative_tolerance) ||
        options.relative_tolerance < 0.0 ||
        !std::isfinite(options.forcing_eta_initial) || options.forcing_eta_initial <= 0.0 ||
        options.forcing_eta_initial >= 1.0 ||
        !std::isfinite(options.forcing_eta_max) || options.forcing_eta_max <= 0.0 ||
        options.forcing_eta_max >= 1.0 || options.forcing_eta_initial > options.forcing_eta_max ||
        !std::isfinite(options.forcing_gamma) || options.forcing_gamma <= 0.0 ||
        options.forcing_gamma > 1.0 ||
        !std::isfinite(options.forcing_alpha) || options.forcing_alpha <= 1.0 ||
        options.forcing_alpha > 2.0 || options.preconditioner_reuse_solves < 1 ||
        (options.forcing_term == ForcingTermStrategy::EisenstatWalker &&
         options.forcing_eta_max < linear_options.relative_tolerance) ||
        (!options.residual_scales.empty() &&
         options.residual_scales.size() != layout_.fieldNames().size()) ||
        (!options.field_scales.empty()&&options.field_scales.size()!=layout_.fieldNames().size()) ||
        std::any_of(options.field_scales.begin(),options.field_scales.end(),[](double scale){return !std::isfinite(scale)||scale<=0.;}) ||
        std::any_of(options.residual_scales.begin(), options.residual_scales.end(),
                    [](double scale) { return !std::isfinite(scale) || scale <= 0.0; })) {
        throw std::runtime_error("Invalid Newton group layout or convergence controls");
    }
    auto inner_history=std::move(statistics.inner);const int calls=statistics.calls+1;
    statistics = {};statistics.inner=std::move(inner_history);statistics.calls=calls;
    auto scaledNorm = [&](const mfem::Vector& value) {
        PerformanceScope measured("reduction.scaled_norm");
        double sum = 0.0;
        for (int i = 0; i < layout_.blocks(); ++i) {
            mfem::Vector block;
            block.MakeRef(const_cast<mfem::Vector&>(value), offsets[i], offsets[i + 1] - offsets[i]);
            block.UseDevice(true);
            const double scale = options.residual_scales.empty() ? 1.0 : options.residual_scales[i];
            sum += (block * block) / (scale * scale);
        }
        return std::sqrt(layout_.parallel() ? runtime_.sum(sum) : sum);
    };
    auto eval = [&](const mfem::Vector& x, EvaluationPoint point, mfem::Vector& residual) {
        ++statistics.residual_evaluations;
        if (!runtime_.allTrue(equation.residual(x, point, residual))) { return false; }
        if (essential.Size()) { residual.SetSubVector(essential, 0.0); }
        return true;
    };

    const auto memory = runtime_.memoryType();
    const bool rescale=!options.field_scales.empty();
    mfem::Vector field_scale(size,memory),field_inverse(size,memory),row_scale(size,memory),row_inverse(size,memory);
    for(auto* vector:{&field_scale,&field_inverse,&row_scale,&row_inverse})vector->UseDevice(true);
    for(int i=0;i<layout_.blocks();++i) {
        const int first=offsets[i],count=offsets[i+1]-first;
        const double f=rescale?options.field_scales[i]:1.,r=rescale&&!options.residual_scales.empty()?options.residual_scales[i]:1.;
        auto* fs=field_scale.ReadWrite();auto* fi=field_inverse.ReadWrite();auto* rs=row_scale.ReadWrite();auto* ri=row_inverse.ReadWrite();
        mfem::forall(count,[=] MFEM_HOST_DEVICE(int j){fs[first+j]=f;fi[first+j]=1./f;rs[first+j]=r;ri[first+j]=1./r;});
    }
    auto fieldNorm=[&](const mfem::Vector& x){mfem::Vector scaled(x);scaled*=field_inverse;const double q=scaled*scaled;return std::sqrt(layout_.parallel()?runtime_.sum(q):q);};
    mfem::Vector fixed;
    fixed.UseDevice(true);
    mfem::Vector base(state);
    if (essential.Size()) {
        prescribed_state.GetSubVector(essential, fixed);
        base.SetSubVector(essential, fixed);
    }
    mfem::Vector step(size, memory), residual(size, memory), rhs(size, memory);
    mfem::Vector trial(size, memory), trial_residual(size, memory);
    double limit = options.absolute_tolerance;
    double initial_norm = 0.;
    double prev_norm = 0.0;
    double prev_eta = options.forcing_eta_initial;
    const bool uniform_residual_scales = options.residual_scales.empty() ||
        std::all_of(options.residual_scales.begin(), options.residual_scales.end(),
                    [&](double s) { return s == options.residual_scales.front(); });
    mfem::Solver* preconditioner = nullptr;
    linear_statistics.converged = false;
    for (int iteration = 0; iteration <= options.max_iterations; ++iteration) {
        if (!eval(base, EvaluationPoint::NewtonBase, residual)) { return false; }
        const double norm = scaledNorm(residual);
        statistics.scaled_residual = norm;
        linear_statistics.final_norm = norm;
        if (!std::isfinite(norm)) { return false; }
        if (iteration == 0) { initial_norm=norm;limit = std::max(limit, options.relative_tolerance * norm); }
        if (options.print_level > 0 && runtime_.isRoot()) {
            std::ostringstream line;
            line << std::setprecision(17) << "Newton " << options.monitor_name
                 << " call " << statistics.calls << " iteration " << iteration
                 << ": scaled_residual=" << norm << ", tolerance=" << limit
                 << ", initial_residual=" << initial_norm
                 << ", normalized_residual_l2=" << norm/(initial_norm>0.?initial_norm:1.)
                 << ", converged=" << (norm <= limit ? 1 : 0);
            std::cout << line.str() << std::endl;
        }
        if (norm <= limit) {
            state = base;
            linear_statistics.converged = true;
            return true;
        }
        if (iteration == options.max_iterations) { return false; }
        bool pc_rebuilt = false;
        bool pc_reused_across_solves = false;
        if (iteration % options.preconditioner_interval == 0) {
            const bool allow_reuse = (iteration == 0 && options.preconditioner_reuse_solves > 1);
            preconditioner = equation.acquirePreconditioner(essential, allow_reuse, pc_rebuilt);
            if (pc_rebuilt) { ++statistics.preconditioner_updates; }
            else { pc_reused_across_solves = allow_reuse; }
        }
        if(iteration==0&&std::getenv("NEXUS_LINEARIZATION_AUDIT_DIR")&&!std::getenv("NEXUS_AUDIT_AFTER_BIND"))equation.auditLinearization(base,preconditioner);
        const mfem::Operator* assembled = options.tangent == TangentStrategy::Assembled
            ? &equation.assembledTangent() : nullptr;
        TangentOperator tangent(size, essential, memory,
            [&](const mfem::Vector& direction, mfem::Vector& value) {
                PerformanceScope profile("newton.tangent_apply");
                if (assembled) {
                    assembled->Mult(direction, value);
                } else if (options.tangent == TangentStrategy::Analytic) {
                    equation.analyticAction(direction, value);
                } else {
                    const double direction_norm = fieldNorm(direction);
                    if (direction_norm == 0.0) { value = 0.0; return; }
                    const double epsilon = std::sqrt(std::numeric_limits<double>::epsilon()) *
                        std::max(1.0, fieldNorm(base)) / direction_norm;
                    trial = base;
                    trial.Add(epsilon, direction);
                    if (!eval(trial, EvaluationPoint::Trial, value)) {
                        throw std::runtime_error("Invalid material state in difference tangent");
                    }
                    value -= residual;
                    value /= epsilon;
                }
            });
        SolverConfig step_linear = linear_options;
        double eta_k = linear_options.relative_tolerance;
        if (options.forcing_term == ForcingTermStrategy::EisenstatWalker) {
            const double eta_min = linear_options.relative_tolerance;
            if (iteration == 0) {
                eta_k = options.forcing_eta_initial;
            } else {
                const double eta_a = options.forcing_gamma * std::pow(norm / prev_norm, options.forcing_alpha);
                const double eta_safe = options.forcing_gamma * std::pow(prev_eta, options.forcing_alpha);
                double eta_b = (eta_safe > 0.1) ? std::max(eta_a, eta_safe) : eta_a;
                if (rescale || uniform_residual_scales) {
                    eta_b = std::max(eta_b, 0.25 * (limit / norm));
                }
                eta_k = eta_b;
            }
            eta_k = std::clamp(eta_k, eta_min, options.forcing_eta_max);
            step_linear.relative_tolerance = eta_k;
        }
        DiagonallyScaledOperator scaled_tangent(tangent,row_inverse,field_scale);
        auto runLinearSolve = [&](mfem::Solver* pc, int& iters, bool& converged,
                                  double& final_norm, double& elapsed) {
            auto solver = makeSolver(step_linear, runtime_, layout_.parallel(), true);
            std::unique_ptr<DiagonallyScaledSolver> scaled_pc;
            mfem::Solver* linear_pc=pc;
            if(rescale&&pc){scaled_pc=std::make_unique<DiagonallyScaledSolver>(*pc,field_inverse,row_scale);linear_pc=scaled_pc.get();}
            std::unique_ptr<PerformanceOperator> measured_pc;
            if (linear_pc) {
                if (Performance::enabled()) {
                    measured_pc = std::make_unique<PerformanceOperator>(*linear_pc, "newton.preconditioner_apply");
                    solver->SetPreconditioner(*measured_pc);
                } else { solver->SetPreconditioner(*linear_pc); }
            }
            solver->SetOperator(rescale?static_cast<mfem::Operator&>(scaled_tangent):static_cast<mfem::Operator&>(tangent));
            if(iteration==0&&std::getenv("NEXUS_AUDIT_AFTER_BIND"))equation.auditLinearization(base,pc);
            rhs = residual;
            rhs *= -1.0;
            if(rescale)rhs*=row_inverse;
            step = 0.0;
            const auto start = std::chrono::steady_clock::now();
            solver->Mult(rhs, step);
            elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            if(rescale)step*=field_scale;
            linear_statistics.solve_seconds += elapsed;
            recordSolve(*solver, linear_statistics);
            iters = solver->GetNumIterations();
            converged = runtime_.allTrue(solver->GetConverged());
            final_norm = solver->GetFinalNorm();
        };
        int lin_iters = 0;
        bool lin_converged = false;
        double lin_final_norm = 0.0, lin_seconds = 0.0;
        runLinearSolve(preconditioner, lin_iters, lin_converged, lin_final_norm, lin_seconds);
        if (!lin_converged && pc_reused_across_solves) {
            preconditioner = equation.refreshPreconditioner(essential);
            ++statistics.preconditioner_updates;
            pc_rebuilt = true;
            int retry_iters = 0;
            double retry_seconds = 0.0;
            runLinearSolve(preconditioner, retry_iters, lin_converged, lin_final_norm, retry_seconds);
            lin_iters += retry_iters;
            lin_seconds += retry_seconds;
        }
        statistics.inner.push_back({iteration, lin_iters, 0, pc_rebuilt,
            lin_converged, norm, lin_final_norm, lin_seconds, statistics.calls, eta_k});
        linear_statistics.converged = false;
        linear_statistics.final_norm = norm;
        if (!lin_converged) { return false; }
        if (essential.Size()) { step.SetSubVector(essential, 0.0); }
        bool accepted = false;
        double alpha = 1.0;
        for (int retry = 0; retry <= options.max_backtracks; ++retry) {
            trial = base;
            trial.Add(alpha, step);
            if (eval(trial, EvaluationPoint::Trial, trial_residual) &&
                scaledNorm(trial_residual) <= (1.0 - 1.0e-4 * alpha) * norm) {
                base = trial;
                accepted = true;
                break;
            }
            if (retry < options.max_backtracks) { ++statistics.backtracks; ++statistics.inner.back().backtracks; }
            alpha *= 0.5;
        }
        if (!accepted) { return false; }
        prev_norm = norm;
        prev_eta = eta_k;
        ++statistics.iterations;
    }
    return false;
}

} // namespace Nexus
