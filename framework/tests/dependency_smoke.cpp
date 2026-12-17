#include "nexus/compat/hypre_compat.hpp"
#include "nexus/solver/pressure_solver_service.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include <iostream>
#include <stdexcept>

int main(int argc, char* argv[])
{
    try {
        Nexus::RuntimeContext runtime(argc, argv, "cpu");
        const auto initial = Nexus::HypreCompatibility::policy();
        Nexus::HyprePolicyGuard guard("dependency smoke");
        Nexus::PressureSolverService::validateCapability(
            {"smoke_consumer", "module_owned_model", false, false, false});
        bool rejected = false;
        try {
            Nexus::PressureSolverService::validateCapability(
                {"", "missing_consumer", false, false, false});
        } catch (const std::exception&) { rejected = true; }
        guard.verify();
        if (!rejected) { throw std::runtime_error("Incomplete capability was accepted"); }
        std::cout << Nexus::HypreCompatibility::dependencyIdentity()
                  << " policy_unchanged=" << guard.unchanged()
                  << " device_policy=" << Nexus::HypreCompatibility::isDevicePolicy(initial)
                  << " incomplete_capability_rejected=1" << std::endl;
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "[Fatal] " << error.what() << std::endl;
        return 1;
    }
}
