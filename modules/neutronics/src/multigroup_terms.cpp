#include "multigroup_data.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/neutronics/multigroup_cross_sections.hpp"
#include "nexus/registry/component_registry.hpp"

namespace Nexus {
using namespace Neutronics;
void registerNeutronBoundary(ComponentRegistry&);
void registerMultigroupObservations(ComponentRegistry&);

void registerMultigroupContributions(ComponentRegistry& registry) {
    registerNeutronBoundary(registry);
    registerMultigroupObservations(registry);
    for (const auto* label : {"diffusion", "removal", "scattering", "fission", "storage"}) {
        registry.registerContribution(std::string("neutronics.") + label,
            [role = std::string(label)](const KernelConfig& k, const ContributionContext& context) {
                EquationPiece piece;
                const auto data = groupData(k, context);
                piece.owner = data;
                piece.data_identities["cross_sections"] = data->identity;
                const auto& fields = k.fields.empty() ? context.system.equation.fields : k.fields;
                const auto& first = context.fields.get(fields.front());
                for (const auto& name : fields) {
                    const auto& field = context.fields.get(name);
                    if (field.descriptor().family != "H1" || field.descriptor().components != 1 ||
                        field.descriptor().order != first.descriptor().order ||
                        field.space().GetMesh() != first.space().GetMesh()) {
                        throw std::runtime_error("Multigroup contribution requires equivalent scalar H1 fields");
                    }
                }

                if (role == "scattering" || role == "fission") {
                    StructuredMassContribution term;
                    term.fields = fields;
                    term.regions = data->materials;
                    term.attribute_region = data->attribute_material;
                    if (role == "scattering") {
                        term.coupling.assign(data->materials * data->groups * data->groups, 0.);
                        for (int m = 0; m < data->materials; ++m)
                            for (int row = 0; row < data->groups; ++row)
                                for (int col = 0; col < data->groups; ++col)
                                    if (row != col)
                                        term.coupling[(m * data->groups + row) * data->groups + col] =
                                            -data->scatter(row, col, m);
                    } else {
                        // Fission is separable: chi_g times the sum of nuSigma_f,g' phi_g'.
                        term.left.resize(data->materials * data->groups);
                        term.right.resize(term.left.size());
                        for (int m = 0; m < data->materials; ++m)
                            for (int g = 0; g < data->groups; ++g) {
                                term.left[m * data->groups + g] = data->property(data->chi, g, m);
                                term.right[m * data->groups + g] = data->property(data->nu_fission, g, m);
                            }
                    }
                    piece.structured_contributions.push_back(std::move(term));
                } else {
                    const auto property = role == "diffusion" ? MultigroupMaterialTerm::Diffusion :
                        role == "removal" ? MultigroupMaterialTerm::Removal : MultigroupMaterialTerm::InverseSpeed;
                    for (int g = 0; g < data->groups; ++g) {
                        Contribution term;
                        term.name = std::to_string(g);
                        term.test_field = term.trial_field = fields[g];
                        term.kind = role == "diffusion" ? NumericalTerm::Diffusion : NumericalTerm::Mass;
                        term.time_derivative = role == "storage";
                        term.attribute_values.resize(first.space().GetMesh()->attributes.Max());
                        for (int a = 0; a < static_cast<int>(term.attribute_values.size()); ++a)
                            term.attribute_values[a] = data->term(property, g, -1,
                                data->attribute_material.empty() ? 0 : data->attribute_material[a]);
                        piece.contributions.push_back(std::move(term));
                    }
                }
                return piece;
            }, groupDataDescriptor());
    }
}
} // namespace Nexus
