#include "nexus/app/application.hpp"
#include "nexus/app/command_line.hpp"
#include "nexus/config/case_loader.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/registry/module_registration.hpp"
#include "nexus/runtime/performance.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include <iostream>
#include <stdexcept>
#include <string>

#ifdef NEXUS_APPLICATION_THERMAL_MODELS
namespace Nexus {
void registerLinearConductivityExample(ComponentRegistry &);
namespace HeatTransfer::Material {
void registerTemporaryThermalMaterials(ComponentRegistry &);
}
} // namespace Nexus
#endif
namespace {
void registerApplicationModules(Nexus::ComponentRegistry& registry) {
    Nexus::registerBuiltModules(registry);
#ifdef NEXUS_APPLICATION_THERMAL_MODELS
    Nexus::registerLinearConductivityExample(registry);
    Nexus::HeatTransfer::Material::registerTemporaryThermalMaterials(registry);
#endif
}
} // namespace

int main(int argc, char *argv[]) {
    try {
        Nexus::PerformanceScope configuration("startup.configuration", false);
        const Nexus::CommandLine command = Nexus::CommandLine::parse(argc, argv);
        if (command.help()) {
            std::cout << Nexus::CommandLine::usage() << std::endl;
            return 0;
        }
        if (command.version()) {
            std::cout << "NEXUS platform" << std::endl;
            return 0;
        }
        Nexus::CaseConfig config = Nexus::CaseLoader().load(command.casePath());
        command.apply(config);
        configuration.stop();
        Nexus::PerformanceScope initialization("startup.runtime", false);
        Nexus::RuntimeContext runtime(argc, argv, config.device, config.device_policy,
                                      config.device_ids);
        initialization.stop();
        runtime.print();
        Nexus::PerformanceScope registration("startup.registration");
        Nexus::Application application(std::move(config), runtime, command.casePath(),
                                       registerApplicationModules);
        registration.stop();
        if (command.inspect()) {
            application.inspect();
            return 0;
        }
        return application.run();
    } catch (const std::exception &error) {
        std::cerr << "[Fatal] " << error.what() << std::endl;
        return 1;
    }
}
