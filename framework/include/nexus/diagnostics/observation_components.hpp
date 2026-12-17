#pragma once
#include "nexus/equation/equation_composition.hpp"
namespace Nexus {
void declareObservationParameters(ContributionDescriptor &);
EquationPiece scheduleObservation(EquationPiece, const KernelConfig &);
void registerScheduledObservations(ComponentRegistry &);
} // namespace Nexus
