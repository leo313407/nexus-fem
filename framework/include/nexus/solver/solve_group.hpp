#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/linear_algebra/block_layout.hpp"
#include "nexus/runtime/evaluation_point.hpp"
#include "nexus/system/linear_system.hpp"

#include <string>
#include <vector>

namespace Nexus {

class RuntimeContext;

enum class GroupSolveMode { Auto, Linear, Nonlinear };
enum class TangentStrategy { Analytic, Assembled, Difference };
enum class ForcingTermStrategy { Constant, EisenstatWalker };
GroupSolveMode groupSolveMode(const std::string& option);
TangentStrategy tangentStrategy(const std::string& option);
ForcingTermStrategy forcingTermStrategy(const std::string& option);

struct EquationDependency {
    std::string term;
    std::string field;
    bool nonlinear = false;
    bool lagged = false;
};

struct NewtonOptions {
    TangentStrategy tangent = TangentStrategy::Analytic;
    double relative_tolerance = 1.0e-9;
    double absolute_tolerance = 1.0e-12;
    int max_iterations = 20;
    int max_backtracks = 12;
    int preconditioner_interval = 1;
    ForcingTermStrategy forcing_term = ForcingTermStrategy::Constant;
    double forcing_eta_initial = 0.1;
    double forcing_eta_max = 0.9;
    double forcing_gamma = 0.9;
    double forcing_alpha = 2.0;
    int preconditioner_reuse_solves = 1;
    std::vector<double> residual_scales;
    std::vector<double> field_scales;
    int print_level = 0;
    std::string monitor_name;
};

struct NewtonIterationStatistics {
    int iteration=0, linear_iterations=0, backtracks=0;
    bool preconditioner_updated=false, linear_converged=false;
    double residual=0, linear_final_norm=0, solve_seconds=0;
    int solve_call=0;
    double linear_relative_tolerance=0.0;
};
struct NewtonStatistics {
    int iterations = 0;
    int backtracks = 0;
    int residual_evaluations = 0;
    int preconditioner_updates = 0;
    double scaled_residual = 0.0;
    std::vector<NewtonIterationStatistics> inner;
    int calls=0;
};

struct GroupLinearization {
    virtual ~GroupLinearization() = default;

    // Trial calls must preserve the cache established by NewtonBase.
    // Return false collectively for a constitutively invalid evaluation.
    virtual bool residual(const mfem::Vector& state, EvaluationPoint point, mfem::Vector& value) = 0;
    virtual void analyticAction(const mfem::Vector& direction, mfem::Vector& value) const = 0;
    virtual const mfem::Operator& assembledTangent() = 0;
    virtual void auditLinearization(const mfem::Vector&, mfem::Solver*) {}
    virtual mfem::Solver* refreshPreconditioner(const mfem::Array<int>& essential) = 0;
    virtual mfem::Solver* acquirePreconditioner(const mfem::Array<int>& essential,
                                                bool allow_reuse, bool& rebuilt) {
        (void)allow_reuse;
        rebuilt = true;
        return refreshPreconditioner(essential);
    }
};

class SolveGroup {
public:
    SolveGroup(const BlockLayout& layout, RuntimeContext& runtime);
    GroupSolveMode resolve(GroupSolveMode requested,
                           const std::vector<EquationDependency>& dependencies) const;
    bool solveLinear(mfem::Operator& op, const mfem::Vector& rhs,
                     mfem::Solver* preconditioner, const SolverConfig& options,
                     mfem::Vector& state, SolveStatistics& statistics) const;
    bool solveNewton(GroupLinearization& equation, const mfem::Array<int>& essential,
                     const mfem::Vector& prescribed_state, const SolverConfig& linear_options,
                     const NewtonOptions& options, mfem::Vector& state,
                     SolveStatistics& linear_statistics, NewtonStatistics& statistics) const;

private:
    BlockLayout layout_;
    RuntimeContext& runtime_;
};

} // namespace Nexus
