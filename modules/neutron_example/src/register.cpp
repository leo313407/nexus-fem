#include "Absorption.hpp"
#include "CrossSection.hpp"
#include <nexus/Components.hpp>
void registerNeutronExample(Nexus::Components &objects) {
    objects.material<CrossSection>("CrossSection");
    objects.kernel<Absorption>("Absorption");
}
