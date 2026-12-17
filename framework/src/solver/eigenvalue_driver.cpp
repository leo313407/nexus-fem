#include "nexus/solver/eigenvalue_driver.hpp"

#include "nexus/runtime/runtime_context.hpp"
#include "nexus/solver/eigen_solver.hpp"
#include "nexus/solver/eigen_system.hpp"
#include "nexus/system/linear_system.hpp"
#include "nexus/time/transient_system.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace Nexus {

EigenvalueDriver::EigenvalueDriver(
    RuntimeContext& runtime, SolveConfig::Eigenvalue config,
    CouplingConfig coupling, std::vector<LinearSystem*> systems,
    StationaryDriver::BeforeSystem before_system, const DependencySchedule* schedule)
    : runtime_(runtime), config_(std::move(config)), systems_(systems),
      driver_(runtime, std::move(coupling), std::move(systems),
              std::move(before_system),
              [this](LinearSystem& system) {
                  if (dynamic_cast<TransientSystem*>(&system)) {
                      throw std::runtime_error(
                          "eigenvalue workflow cannot execute transient system " +
                          system.name());
                  }
                  auto* eigen = dynamic_cast<EigenSystem*>(&system);
                  if (!eigen) { return system.solve(); }
                  eigen->prepareEigenproblem();
                  EigenSolverOptions options;
                  options.max_iterations = config_.max_iterations;
                  options.eigenvalue_tolerance = config_.eigenvalue_tolerance;
                  options.residual_tolerance = config_.residual_tolerance;
                  options.initial_eigenvalue = config_.initial_eigenvalue;
                  options.print_level = config_.print_level;
                  const auto statistics = EigenSolver::solvePower(
                      eigen->eigenOperatorA(), eigen->eigenOperatorB(),
                      eigen->eigenvector(), runtime_,
                      [eigen](const mfem::Vector& rhs, mfem::Vector& solution) {
                          return eigen->solveEigenOperatorA(rhs, solution);
                      }, options);
                  eigen->completeEigenproblem(statistics);
                  return statistics.converged;
              },
              "eigenvalue", schedule)
{
    const auto count = std::count_if(
        systems_.begin(), systems_.end(),
        [](const LinearSystem* system) {
            return dynamic_cast<const EigenSystem*>(system) != nullptr;
        });
    if (count == 0) {
        throw std::runtime_error(
            "eigenvalue workflow requires at least one EigenSystem participant");
    }
    if (config_.method != "power") {
        throw std::runtime_error(
            "eigenvalue workflow currently supports method=power");
    }
}

bool EigenvalueDriver::run() { return driver_.run(); }

} // namespace Nexus
