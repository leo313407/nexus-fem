#pragma once
#include "nexus/solver/solve_group.hpp"
namespace Nexus {
// Opt-in serial reference experiment; never used by normal solve execution.
void writeLinearizationAudit(GroupLinearization&, const mfem::Vector& base,
    const mfem::Array<int>& essential, mfem::Solver* preconditioner,
    const mfem::Operator& approximate, const mfem::Vector& diagonal, MPI_Comm);
}
