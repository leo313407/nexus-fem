#include "nexus/neutronics/exponential_feedback.hpp"
#include "two_group_data.hpp"
#include <nexus/Components.hpp>
namespace Nexus {
using namespace Neutronics;
void registerTwoGroupObservations(ComponentRegistry &);
void registerTwoGroupContributions(ComponentRegistry &registry) {
    registerTwoGroupObservations(registry);
    for (const auto *label :
         {"diffusion", "absorption", "removal", "downscatter", "fission", "storage"})
        registry.registerContribution(
            std::string("neutronics.two_group.") + label,
            [role = std::string(label)](const KernelConfig &k, const ContributionContext &c) {
                auto p = twoGroupPiece(k, c);
                auto data = std::static_pointer_cast<TwoGroupData>(p.owner);
                const auto &fields = k.fields.empty() ? c.system.equation.fields : k.fields;
                auto add = [&](int row, int col, NumericalTerm kind, int property,
                               double scale = 1.) {
                    const auto name = std::to_string(row) + "_" + std::to_string(col) + "_" +
                                      std::to_string(property);
                    if (property >= 0)
                        data->family->append(p, name, fields[row], fields[col], kind, property,
                                             scale);
                    else {
                        Contribution term;
                        term.name = name;
                        term.test_field = fields[row];
                        term.trial_field = fields[col];
                        term.kind = kind;
                        term.attribute_values.assign(
                            c.fields.get(fields[row]).space().GetMesh()->attributes.Max(),
                            1. / data->xs.speed[row]);
                        term.time_derivative = true;
                        p.contributions.push_back(std::move(term));
                    }
                };
                if (role == "diffusion") {
                    add(0, 0, NumericalTerm::Diffusion, 0);
                    add(1, 1, NumericalTerm::Diffusion, 1);
                } else if (role == "absorption") {
                    add(0, 0, NumericalTerm::Mass, 2);
                    add(1, 1, NumericalTerm::Mass, 3);
                } else if (role == "removal")
                    add(0, 0, NumericalTerm::Mass, 4);
                else if (role == "downscatter")
                    add(1, 0, NumericalTerm::Mass, 4, -1.);
                else if (role == "fission") {
                    add(0, 0, NumericalTerm::Mass, 5);
                    add(0, 1, NumericalTerm::Mass, 6);
                } else {
                    add(0, 0, NumericalTerm::Mass, -1);
                    add(1, 1, NumericalTerm::Mass, -1);
                }
                return p;
            },
            twoGroupDescriptor());
}
} // namespace Nexus
