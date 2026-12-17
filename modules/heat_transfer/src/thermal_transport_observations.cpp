#include "nexus/diagnostics/standard_observations.hpp"
#include "thermal_transport_properties.hpp"
namespace Nexus {
std::vector<Observation> ThermalTransportProperties::observations() {
    // Stored energy for the currently supported constant/frozen capacity.
    return {scalarIntegralObservation(temperature, &capacityCoefficient())};
}
void ThermalTransportProperties::declareDiagnostics(EquationPiece &piece) {
    resources->attachDiagnostics(piece,
                                 {{{"mass_density", 1}, "density"},
                                  {{"specific_heat_capacity", 1}, "heat_capacity"},
                                  {{"thermal_conductivity", 1}, "conductivity"},
                                  {{"thermal_source", 1}, "source"}},
                                 {"temperature", 1}, "conductivity",
                                 {{{"thermal_conductivity", 1}, "conductivity"}});
    piece.constant_metrics["thermal_stabilization_supg"] =
        parameters.stabilization == "supg" ? 1. : 0.;
    piece.constant_metrics["coupled_quadrature_source"] = source_is_quadrature ? 1. : 0.;
    piece.constant_metrics["coupled_source_device_update"] =
        source_is_quadrature && runtime.usesDevice() ? 1. : 0.;
}
} // namespace Nexus
