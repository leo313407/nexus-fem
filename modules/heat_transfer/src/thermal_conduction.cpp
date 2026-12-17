#include "nexus/Components.hpp"
#include "nexus/heat_transfer/material/linear_thermal_conductivity_material.hpp"
#include "nexus/heat_transfer/material/constant_conductivity.hpp"

namespace Nexus {
void registerThermalContributions(ComponentRegistry& registry) {
    Components objects(registry);
    objects.material<HeatTransfer::LinearConductivity>("heat_transfer.linear_thermal_conductivity");
    Components::ScalarProperty conductivity{"thermal_conductivity","temperature","temperature","K",{},{}};
    conductivity.parameters.optional("conductivity",ComponentParameterKind::Scalar,1.)
        .optional("reference_temperature",ComponentParameterKind::Scalar,0.)
        .optional("temperature_coefficient",ComponentParameterKind::Scalar,0.);
    conductivity.inline_value=[](const ComponentParameters& p) {
        const double value=std::get<double>(p.at("conductivity"));
        const double slope=std::get<double>(p.at("temperature_coefficient"));
        if(slope==0) return Components::materialResponse<HeatTransfer::ConstantConductivity>(
            "thermal.constant",{{"value",value}});
        return Components::materialResponse<HeatTransfer::LinearConductivity>(
            "heat_transfer.linear_thermal_conductivity",{{"reference_value",value},
             {"reference_temperature",p.at("reference_temperature")},{"temperature_coefficient",slope}});
    };
    objects.diffusion("thermal.conduction",conductivity);
    objects.propertyObservation("thermal.conductivity",conductivity);
}
}
