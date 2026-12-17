#include "nexus/solver/krylov_solver_factory.hpp"

#include <stdexcept>
#include "nexus/runtime/performance.hpp"

namespace Nexus {
namespace {
template<class Base> class MeasuredKrylov final:public Base {
public:using Base::Base;
protected:
    mfem::real_t Dot(const mfem::Vector& x,const mfem::Vector& y) const override {
        PerformanceScope scope("reduction.krylov_dot");return Base::Dot(x,y);
    }
};
template<class Base> std::unique_ptr<Base> makeKrylov(bool parallel,MPI_Comm comm) {
    if(Performance::enabled()) {
        if(parallel)return std::make_unique<MeasuredKrylov<Base>>(comm);
        return std::make_unique<MeasuredKrylov<Base>>();
    }
    if(parallel)return std::make_unique<Base>(comm);return std::make_unique<Base>();
}
}


std::unique_ptr<mfem::IterativeSolver> KrylovSolverFactory::create(
    const SolverConfig& config, bool parallel, bool symmetric_operator, MPI_Comm communicator)
{
    std::unique_ptr<mfem::IterativeSolver> solver;
    if (config.type == "cg") {
        if (!symmetric_operator) { throw std::runtime_error("CG requires a symmetric positive-definite operator declaration"); }
        solver = makeKrylov<mfem::CGSolver>(parallel,communicator);
    } else if (config.type == "minres") {
        if (!symmetric_operator) { throw std::runtime_error("MINRES requires a symmetric block operator graph"); }
        solver = makeKrylov<mfem::MINRESSolver>(parallel,communicator);
    } else if (config.type == "gmres") {
        auto result = makeKrylov<mfem::GMRESSolver>(parallel,communicator);
        result->SetKDim(config.krylov_dimension);
        solver = std::move(result);
    } else if (config.type == "fgmres") {
        auto result = makeKrylov<mfem::FGMRESSolver>(parallel,communicator);
        result->SetKDim(config.krylov_dimension);
        solver = std::move(result);
    } else {
        throw std::runtime_error("Krylov factory supports cg, minres, gmres, and fgmres");
    }
    solver->SetRelTol(config.relative_tolerance);
    solver->SetAbsTol(config.absolute_tolerance);
    solver->SetMaxIter(config.max_iterations);
    solver->SetPrintLevel(config.print_level);
    return solver;
}

} // namespace Nexus
