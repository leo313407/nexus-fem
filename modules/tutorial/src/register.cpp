#include "ConductiveLoss.hpp"
#include "Conductivity.hpp"
#include "CubicReaction.hpp"
#include "CubicStorage.hpp"
#include "CubicBoundary.hpp"
#include "Exchange.hpp"
#include "LinearResistance.hpp"
#include "LinearTemperature.hpp"
#include "NonlinearFlux.hpp"
#include "WallExchange.hpp"
#include "WallFlux.hpp"
#include "WallTemperature.hpp"
#include <nexus/Components.hpp>

void registerTutorial(Nexus::Components &components) {
    components.kernel<CubicStorage>("CubicStorage");
    components.functional<CubicStorage>("StoredQuantity");
    components.boundary<CubicBoundary>("CubicBoundary");
    components.functional<CubicBoundary>("BoundaryExchange");
    components.kernel<Exchange>("Exchange");
    components.boundary<WallExchange>("WallExchange");
    components.boundary<WallFlux>("WallFlux");
    components.material<Nexus::Tutorial::LinearResistance>("LinearResistance");
    Nexus::Components::ScalarProperty resistance{
        "hydraulic_resistance",
        "velocity",
        "velocity",
        "m/s",
        Nexus::Tutorial::LinearResistance::validParams().schema(),
        {}};
    resistance.inline_value = [](const Nexus::ComponentParameters &p) {
        return Nexus::Components::materialResponse<Nexus::Tutorial::LinearResistance>(
            "LinearResistance", p);
    };
    components.vectorMass("Resistance", resistance,
                          Nexus::Tutorial::LinearResistance::validParams().inputs());
    components.boundary<WallTemperature>("WallTemperature");
    components.kernel<NonlinearFlux>("NonlinearFlux");
    components.function<LinearTemperature>("LinearTemperature");
    components.kernel<CubicReaction>("CubicReaction");
    components.kernel<ConductiveLoss>("ConductiveLoss");
    components.material<Conductivity>("Conductivity");
    components.diffusion("Conduction", "temperature", "K", "thermal_conductivity");
}
