#pragma once
#include "nexus/equation/equation_composition.hpp"
#include "nexus/material/bound_scalar_family.hpp"
#include "nexus/neutronics/two_group_cross_sections.hpp"
namespace Nexus {
class Field;
}
namespace Nexus::Neutronics {
struct TwoGroupData {
    TwoGroupCrossSections xs;
    double temperature = 0.;
    std::shared_ptr<BoundScalarFamily> family;
    std::vector<double> values;
    std::string identity;
};
ContributionDescriptor twoGroupDescriptor();
std::shared_ptr<TwoGroupData> twoGroupData(const KernelConfig &, const ContributionContext &);
EquationPiece twoGroupPiece(const KernelConfig &, const ContributionContext &);
} // namespace Nexus::Neutronics
