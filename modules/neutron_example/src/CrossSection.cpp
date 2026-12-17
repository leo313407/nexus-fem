#include "CrossSection.hpp"
#include <cmath>
Nexus::Parameters CrossSection::validParams() {
    Nexus::Parameters p;
    p.requiredReal("base", "1/m", "Reference macroscopic cross section")
        .requiredReal("slope", "1/K", "Logarithmic temperature slope")
        .requiredReal("reference", "K", "Reference temperature")
        .input("temperature", "temperature", "K")
        .property("section", "macroscopic_cross_section", "1/m");
    return p;
}
CrossSection::CrossSection(const Nexus::Parameters &p)
    : temperature_(p.input("temperature")), reference_(p.real("reference")), base_(p.real("base")),
      slope_(p.real("slope")) {}
MFEM_HOST_DEVICE double CrossSection::value(Nexus::Point x) const {
    return base_ * exp(slope_ * (x[temperature_] - reference_));
}
MFEM_HOST_DEVICE double CrossSection::direction(Nexus::Point x, Nexus::Point dx) const {
    return value(x) * slope_ * dx[temperature_];
}
