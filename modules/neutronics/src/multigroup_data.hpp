#pragma once
#include "nexus/neutronics/multigroup_cross_sections.hpp"
#include "nexus/equation/equation_composition.hpp"
namespace Nexus::Neutronics {
ContributionDescriptor groupDataDescriptor();
std::shared_ptr<MultigroupCrossSections> groupData(const KernelConfig&,const ContributionContext&);
}
