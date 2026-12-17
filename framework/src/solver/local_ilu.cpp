#include "nexus/solver/local_ilu.hpp"
#include "nexus/runtime/performance.hpp"
#include <stdexcept>
#include <utility>

namespace Nexus {

LocalILU::LocalILU(const LocalILUConfig& c, const mfem::HypreParMatrix& matrix,
                 std::string identity) : identity_(std::move(identity))
{
    if (c.fill_level < 0 || c.fill_level > 1 ||
        (c.reordering != "rcm" && c.reordering != "none") ||
        (c.triangular_solve != "direct" && c.triangular_solve != "iterative") ||
        c.lower_iterations < 1 || c.upper_iterations < 1)
        throw std::runtime_error("Invalid local_ilu controls");
    SetType(0);
    SetLevelOfFill(c.fill_level);
    SetLocalReordering(c.reordering == "rcm" ? 1 : 0);
    SetMaxIter(1);
    SetTol(0.);
    SetPrintLevel(0);
    HYPRE_Solver handle = *this;
    auto check = [](HYPRE_Int status) {
        if (status) throw std::runtime_error("HYPRE rejected local_ilu triangular solve controls");
    };
    check(HYPRE_ILUSetTriSolve(handle, c.triangular_solve == "direct" ? 1 : 0));
    if (c.triangular_solve == "iterative") {
        check(HYPRE_ILUSetLowerJacobiIters(handle, c.lower_iterations));
        check(HYPRE_ILUSetUpperJacobiIters(handle, c.upper_iterations));
    }
    SetOperator(matrix);
}

void LocalILU::Setup(const mfem::HypreParVector& b, mfem::HypreParVector& x) const
{
    if (setup_called) return;
    PerformanceContext context(identity_);
    PerformanceScope scope("ilu.setup");
    mfem::HypreILU::Setup(b, x);
}

void LocalILU::Mult(const mfem::HypreParVector& b, mfem::HypreParVector& x) const
{
    PerformanceContext context(identity_);
    // Inclusive: lazy setup + application. Exclusive: application only.
    // Preserve MFEM's ordering, including initialization and vector access.
    PerformanceScope scope("ilu.apply");
    mfem::HypreILU::Mult(b, x);
}

void LocalILU::Mult(const mfem::Vector& b, mfem::Vector& x) const
{
    PerformanceContext context(identity_);
    // Exclusive time isolates MFEM vector wrapping/copying from Hypre work.
    PerformanceScope scope("ilu.vector");
    mfem::HypreILU::Mult(b, x);
}

} // namespace Nexus
