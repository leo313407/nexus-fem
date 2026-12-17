#pragma once

#include "nexus/solver/eigen_solver.hpp"

namespace mfem {
class Operator;
class Vector;
}

namespace Nexus {

/**
 * Physics-independent algebra contract for a generalized eigenproblem.
 *
 * A module assembles and owns the operators, preconditioner and backend vector.
 * The platform owns the eigensolver iteration and workflow lifecycle.
 */
class EigenSystem {
public:
    virtual ~EigenSystem() = default;

    virtual void prepareEigenproblem() = 0;
    virtual const mfem::Operator& eigenOperatorA() const = 0;
    virtual const mfem::Operator& eigenOperatorB() const = 0;
    virtual mfem::Vector& eigenvector() = 0;
    virtual bool solveEigenOperatorA(const mfem::Vector& rhs,
                                     mfem::Vector& solution) = 0;
    virtual void completeEigenproblem(const EigenSolveStatistics& statistics) = 0;
};

} // namespace Nexus
