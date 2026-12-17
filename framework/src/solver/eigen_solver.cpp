#include "nexus/solver/eigen_solver.hpp"
#include "nexus/runtime/performance.hpp"

#include "nexus/runtime/runtime_context.hpp"

#include <cmath>
#include <algorithm>
#include <iostream>
#include <stdexcept>

namespace Nexus {
namespace {

double globalNorm(const mfem::Vector& value, const RuntimeContext& runtime)
{
    PerformanceScope measured("reduction.eigen_norm");
    const double local_square = value * value;
    return std::sqrt(std::max(0.0, runtime.sum(local_square)));
}

double globalDot(const mfem::Vector& left, const mfem::Vector& right,
                 const RuntimeContext& runtime)
{
    PerformanceScope measured("reduction.eigen_dot");
    return runtime.sum(left * right);
}

} // namespace

EigenSolveStatistics EigenSolver::solvePower(
    const mfem::Operator& operator_a,
    const mfem::Operator& operator_b,
    mfem::Vector& eigenvector,
    const RuntimeContext& runtime,
    const EigenLinearSolve& solve_a,
    const EigenSolverOptions& options)
{
    if (!solve_a) { throw std::runtime_error("EigenSolver requires an A-operator solve callback"); }
    if (operator_a.Height() != operator_a.Width() ||
        operator_b.Height() != operator_b.Width() ||
        operator_a.Height() != operator_b.Height() ||
        eigenvector.Size() != operator_a.Width()) {
        throw std::runtime_error("EigenSolver operator and vector dimensions do not match");
    }
    if (options.max_iterations <= 0 || options.eigenvalue_tolerance <= 0.0 ||
        options.residual_tolerance <= 0.0 || !std::isfinite(options.initial_eigenvalue) ||
        options.initial_eigenvalue == 0.0) {
        throw std::runtime_error("Invalid eigenvalue solver options");
    }

    const auto memory_type = eigenvector.GetMemory().GetMemoryType();
    mfem::Vector b_x(eigenvector.Size(), memory_type);
    mfem::Vector next(eigenvector.Size(), memory_type);
    mfem::Vector a_x(eigenvector.Size(), memory_type);
    mfem::Vector residual(eigenvector.Size(), memory_type);

    double vector_norm = globalNorm(eigenvector, runtime);
    if (vector_norm == 0.0) {
        eigenvector = 1.0;
        vector_norm = globalNorm(eigenvector, runtime);
    }
    if (!std::isfinite(vector_norm) || vector_norm == 0.0) {
        throw std::runtime_error("EigenSolver received an invalid initial vector");
    }
    eigenvector *= 1.0 / vector_norm;

    EigenSolveStatistics result;
    double previous_eigenvalue = options.initial_eigenvalue;
    for (int iteration = 1; iteration <= options.max_iterations; ++iteration) {
        operator_b.Mult(eigenvector, b_x);
        const double production_norm = globalNorm(b_x, runtime);
        if (!std::isfinite(production_norm) || production_norm == 0.0) {
            throw std::runtime_error("EigenSolver encountered a zero Bx vector");
        }
        next = 0.0;
        if (!solve_a(b_x, next)) {
            throw std::runtime_error("EigenSolver A-operator solve failed");
        }
        const double next_norm = globalNorm(next, runtime);
        if (!std::isfinite(next_norm) || next_norm == 0.0) {
            throw std::runtime_error(
                "EigenSolver A-operator solve produced an invalid vector (norm=" +
                std::to_string(next_norm) + ")");
        }
        next *= 1.0 / next_norm;

        operator_b.Mult(next, b_x);
        operator_a.Mult(next, a_x);
        const double denominator = globalDot(next, a_x, runtime);
        const double numerator = globalDot(next, b_x, runtime);
        if (!std::isfinite(denominator) || !std::isfinite(numerator) ||
            denominator == 0.0 || numerator == 0.0) {
            throw std::runtime_error("EigenSolver produced an invalid generalized Rayleigh quotient");
        }
        const double eigenvalue = numerator / denominator;
        residual = a_x;
        residual.Add(-1.0 / eigenvalue, b_x);
        const double residual_norm = globalNorm(residual, runtime);
        const double change = std::abs(eigenvalue - previous_eigenvalue) /
            std::max(1.0, std::abs(eigenvalue));

        eigenvector = next;
        result.iterations = iteration;
        result.eigenvalue = eigenvalue;
        result.eigenvalue_change = change;
        result.residual_norm = residual_norm;
        if (options.print_level > 0 && runtime.isRoot()) {
            std::cout << "eigen iteration " << iteration
                      << " k=" << eigenvalue
                      << " dk=" << change
                      << " residual=" << residual_norm << '\n';
        }
        if (change <= options.eigenvalue_tolerance &&
            residual_norm <= options.residual_tolerance) {
            result.converged = true;
            break;
        }
        previous_eigenvalue = eigenvalue;
    }
    return result;
}

} // namespace Nexus
