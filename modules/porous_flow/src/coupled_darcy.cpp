#include <nexus/Components.hpp>
#include "nexus/porous_flow/LinearResistance.hpp"
namespace Nexus {
void registerDarcyContributions(ComponentRegistry& registry) {
    Components objects(registry);
    Components::ScalarProperty resistance{"hydraulic_resistance","velocity","velocity","m/s",PorousFlow::LinearResistance::validParams().schema(),{}};
    resistance.inline_value=[](const ComponentParameters& p) {
        return Components::materialResponse<PorousFlow::LinearResistance>("darcy.linear_resistance",p);
    };
    objects.vectorMass("darcy.resistance",resistance,PorousFlow::LinearResistance::validParams().inputs());
}
}
