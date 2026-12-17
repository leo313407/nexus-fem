#include "nexus/solver/steady_driver.hpp"

#include "nexus/system/linear_system.hpp"
#include "nexus/time/transient_system.hpp"

#include <stdexcept>
#include <utility>

namespace Nexus {

SteadyDriver::SteadyDriver(
    RuntimeContext& runtime, CouplingConfig coupling,
    std::vector<LinearSystem*> systems,
    StationaryDriver::BeforeSystem before_system, const DependencySchedule* schedule)
    : driver_(runtime, std::move(coupling), std::move(systems),
              std::move(before_system),
              [](LinearSystem& system) {
                  if (dynamic_cast<TransientSystem*>(&system)) {
                      throw std::runtime_error(
                          "steady workflow cannot execute transient system " +
                          system.name());
                  }
                  return system.solve();
              },
              "steady", schedule) {}

bool SteadyDriver::run() { return driver_.run(); }

} // namespace Nexus
