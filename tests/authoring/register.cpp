#include <nexus/Components.hpp>
#include "CubicReaction.hpp"
#include "ConductiveLoss.hpp"
#include "Conductivity.hpp"
#include "ValueOnlyConductivity.hpp"
#include "VersionedReaction.hpp"
void registerQualification(Nexus::Components& c) {
    c.kernel<VersionedReaction>("VersionedReaction");
    c.kernel<CubicReaction>("CubicReaction");
    c.kernel<ConductiveLoss>("ConductiveLoss");
    c.material<Conductivity>("Conductivity");
    c.material<ValueOnlyConductivity>("ValueOnlyConductivity");
    c.diffusion("Conduction", "temperature", "K", "thermal_conductivity");
}
