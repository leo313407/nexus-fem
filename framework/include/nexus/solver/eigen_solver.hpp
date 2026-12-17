#pragma once

#include "mfem.hpp"

#include <functional>

namespace Nexus {

class RuntimeContext;

/** A backend-independent linear solve used by a generalized eigenproblem. */
using EigenLinearSolve = std::function<bool(const mfem::Vector& rhs,
                                            mfem::Vector& solution)>;

struct EigenSolverOptions {
    int max_iterations = 100;
    double eigenvalue_tolerance = 1.0e-8;
    double residual_tolerance = 1.0e-8;
    double initial_eigenvalue = 1.0;
    int print_level = 0;
};

struct EigenSolveStatistics {
    bool converged = false;
    int iterations = 0;
    double eigenvalue = 0.0;
    double eigenvalue_change = 0.0;
    double residual_norm = 0.0;
};

/**
 * Generic power iteration for A x = (1/lambda) B x.
 *
 * The framework owns only the iteration, normalization and convergence logic.
 * Physical modules provide operators A and B and a linear solve for A. All
 * operator applications and vector reductions remain in the supplied
 * backend/runtime, so PA, matrix-free, MPI and device-resident vectors are
 * supported without exposing physical data to the framework.
 */
class EigenSolver {
public:
    static EigenSolveStatistics solvePower(
        const mfem::Operator& operator_a,
        const mfem::Operator& operator_b,
        mfem::Vector& eigenvector,
        const RuntimeContext& runtime,
        const EigenLinearSolve& solve_a,
        const EigenSolverOptions& options = {});
};

} // namespace Nexus
