#include "MassInlet.hpp"
#include "ConductiveOutflow.hpp"
#include "AffineTemperature.hpp"
#include "AffinePressure.hpp"
#include "AbsorptionSection.hpp"
#include "Conductivity.hpp"
#include "Density.hpp"
#include "HeatCapacity.hpp"
#include "SensibleEnthalpy.hpp"
#include "EnthalpyFlux.hpp"
#include "EnthalpyOutflow.hpp"
#include "SolidSensibleStorage.hpp"
#include "FluidEnthalpyStorage.hpp"
#include "NeutronDiffusivity.hpp"
#include "ProductionSection.hpp"
#include "Absorption.hpp"
#include "AxialVelocity.hpp"
#include "Decay.hpp"
#include "EnergyFlux.hpp"
#include "Exchange.hpp"
#include "FissionHeat.hpp"
#include "FluidMass.hpp"
#include "FluidStorage.hpp"
#include "MassFlux.hpp"
#include "Production.hpp"
#include "SolidStorage.hpp"
#include "EnergyOutflow.hpp"
#include "MassOutflow.hpp"
#include "TopTemperature.hpp"
#include <nexus/Components.hpp>
using namespace SimplifiedPWR;
void registerSimplifiedPWR(Nexus::Components& c) {
    c.material<AbsorptionSection>("AbsorptionSection");
    c.material<Conductivity>("Conductivity");
    c.material<Density>("Density");
    c.material<HeatCapacity>("HeatCapacity");
    c.material<SensibleEnthalpy>("SensibleEnthalpy");
    c.kernel<EnthalpyFlux>("EnthalpyFlux");
    c.boundary<EnthalpyOutflow>("EnthalpyOutflow");
    c.kernel<SolidSensibleStorage>("SolidSensibleStorage");
    c.kernel<FluidEnthalpyStorage>("FluidEnthalpyStorage");
    c.functional<EnthalpyOutflow>("EnthalpyOutflowIntegral");
    c.functional<SolidSensibleStorage>("SolidSensibleStorageIntegral");
    c.functional<FluidEnthalpyStorage>("FluidEnthalpyStorageIntegral");
    c.material<NeutronDiffusivity>("NeutronDiffusivity");
    c.material<ProductionSection>("ProductionSection");
    c.kernel<Absorption>("Absorption");
    c.kernel<AxialVelocity>("AxialVelocity");
    c.kernel<Decay>("Decay");
    c.kernel<EnergyFlux>("EnergyFlux");
    c.kernel<Exchange>("Exchange");
    c.kernel<FissionHeat>("FissionHeat");
    c.kernel<FluidMass>("FluidMass");
    c.kernel<FluidStorage>("FluidStorage");
    c.kernel<MassFlux>("MassFlux");
    c.kernel<Production>("Production");
    c.kernel<SolidStorage>("SolidStorage");
    c.boundary<EnergyOutflow>("EnergyOutflow");
    c.boundary<MassOutflow>("MassOutflow");
    c.boundary<MassInlet>("MassInlet");
    c.boundary<ConductiveOutflow>("ConductiveOutflow");
    c.functional<ConductiveOutflow>("ConductiveOutflowIntegral");
    c.function<AffineTemperature>("AffineTemperature");
    c.function<AffinePressure>("AffinePressure");
    c.function<TopTemperature>("TopTemperature");
    c.functional<FissionHeat>("FissionHeatIntegral");
    c.functional<Exchange>("ExchangeIntegral");
    c.functional<FluidMass>("FluidMassIntegral");
    c.functional<SolidStorage>("SolidStorageIntegral");
    c.functional<FluidStorage>("FluidStorageIntegral");
    c.functional<AxialVelocity>("AxialVelocityIntegral");
    c.functional<MassOutflow>("MassOutflowIntegral");
    c.functional<EnergyOutflow>("EnergyOutflowIntegral");
    c.diffusion("NeutronDiffusion","neutron_flux","1/(m2 s)","pwr_diffusivity");
    c.diffusion("Conduction","temperature","K","pwr_conductivity");
}
