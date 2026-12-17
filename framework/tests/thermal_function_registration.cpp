#include <nexus/Components.hpp>
#include "LinearTemperature.hpp"
namespace Nexus {
void registerThermalFunctionQualification(ComponentRegistry& registry) {
    Components components(registry);
    components.function<LinearTemperature>("LinearTemperature");
}
}
