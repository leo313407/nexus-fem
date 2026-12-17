#include "nexus/runtime/runtime_context.hpp"
#include "nexus/solver/eigen_solver.hpp"

#include "mfem.hpp"

#include <cmath>
#include <iostream>

namespace {

class DiagonalOperator final : public mfem::Operator {
public:
    explicit DiagonalOperator(const mfem::Vector& diagonal)
        : mfem::Operator(diagonal.Size()), diagonal_(diagonal) {}

    void Mult(const mfem::Vector& x, mfem::Vector& y) const override
    {
        y.SetSize(x.Size(), x.GetMemory().GetMemoryType());
        y = x;
        y *= diagonal_;
    }

private:
    mfem::Vector diagonal_;
};

} // namespace

int main(int argc, char** argv)
{
    Nexus::RuntimeContext runtime(argc, argv, "cpu");
    mfem::Vector loss_diagonal({1.0, 2.0});
    mfem::Vector production_diagonal({1.0, 0.5});
    DiagonalOperator loss(loss_diagonal), production(production_diagonal);
    mfem::Vector eigenvector({1.0, 1.0});
    const auto stats = Nexus::EigenSolver::solvePower(
        loss, production, eigenvector, runtime,
        [](const mfem::Vector& rhs, mfem::Vector& solution) {
            solution = rhs;
            solution[0] /= 1.0;
            solution[1] /= 2.0;
            return true;
        },
        Nexus::EigenSolverOptions{100, 1.0e-10, 1.0e-10, 1.0, 0});
    if (!stats.converged || std::abs(stats.eigenvalue - 1.0) > 1.0e-8 ||
        stats.residual_norm > 1.0e-8) {
        std::cerr << "eigen solver regression failed: k=" << stats.eigenvalue
                  << " residual=" << stats.residual_norm << '\n';
        return 1;
    }
    return 0;
}
