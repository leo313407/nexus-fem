#include "nexus/equation/equation_composition.hpp"
#include "nexus/registry/component_registry.hpp"
#include <sstream>
#include <iomanip>
#include <type_traits>
#include "nexus/neutronics/multigroup_cross_sections.hpp"
#include "nexus/boundary/boundary_marker.hpp"
#include "nexus/config/system_settings.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/diagnostics/domain_integral.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "multigroup_data.hpp"
namespace Nexus {
namespace {
bool boundaryApplies(const BoundaryConfig& boundary, int group)
{
    const auto found = boundary.parameters.find("groups");
    if (found != boundary.parameters.end()) {
        const auto* groups = std::get_if<std::vector<double>>(&found->second);
        if (!groups) { throw std::runtime_error("boundary groups must be numeric"); }
        return std::any_of(groups->begin(), groups->end(), [group](double value) {
            return std::isfinite(value) && std::abs(value - group) < 1.0e-12;
        });
    }
    const auto single = boundary.parameters.find("group");
    if (single == boundary.parameters.end()) { return true; }
    if (const auto* value = std::get_if<double>(&single->second)) {
        return std::abs(*value - group) < 1.0e-12;
    }
    if (const auto* value = std::get_if<std::string>(&single->second)) {
        return *value == "all" || *value == "both";
    }
    throw std::runtime_error("boundary group must be an integer or all");
}

double boundaryAlpha(const BoundaryConfig& boundary)
{
    if (boundary.type == "reflective") { return 0.0; }
    if (boundary.type == "vacuum") { return 0.5; }
    if (boundary.type != "albedo") {
        throw std::runtime_error(
            "multigroup diffusion boundaries must be vacuum, reflective, or albedo");
    }
    if (!boundary.coefficient.empty() || !std::isfinite(boundary.value) ||
        boundary.value < 0.0 || boundary.value > 1.0) {
        throw std::runtime_error("multigroup albedo value must be in [0,1]");
    }
    return (1.0 - boundary.value) / (2.0 * (1.0 + boundary.value));
}

void validateBoundaries(const mfem::Mesh& mesh, const std::vector<BoundaryConfig>& boundaries,
                        int groups)
{
    std::vector<std::vector<mfem::Array<int>>> channels(static_cast<std::size_t>(groups));
    for (const auto& boundary : boundaries) {
        (void)boundaryAlpha(boundary);
        const auto marker = boundaryMarker(mesh, boundary.attributes);
        for (int group = 0; group < groups; ++group) {
            if (boundaryApplies(boundary, group)) {
                channels[static_cast<std::size_t>(group)].push_back(marker);
            }
        }
    }
    std::vector<std::string> names;
    names.reserve(static_cast<std::size_t>(groups));
    for (int group = 0; group < groups; ++group) {
        names.push_back("group_" + std::to_string(group));
    }
    validateBoundaryCoverage(mesh, channels, names, "multigroup diffusion");
}

}
namespace Neutronics {
ContributionDescriptor groupDataDescriptor() {
    ContributionDescriptor d;d.description="Multigroup material contribution family";
    for(const auto* key:{"diffusion","absorption","neutron_speed","nu_fission","chi","scattering","material_attributes"})d.parameters.optional(key,ComponentParameterKind::Vector,std::vector<double>{});
    for(const auto* key:{"cross_sections_table_file","scattering_table_file","diffusion_file","absorption_file","neutron_speed_file","nu_fission_file","chi_file","scattering_file","diffusion_column","absorption_column","neutron_speed_column","nu_fission_column","chi_column","table_group","table_material","scattering_target","scattering_source","scattering_value","scattering_material","scattering_column_prefix"})d.parameters.optional(key,ComponentParameterKind::String,std::string{});
    d.parameters.optional("groups",ComponentParameterKind::Scalar,-1.).optional("material_count",ComponentParameterKind::Scalar,1.).optional("table_group_base",ComponentParameterKind::Scalar,0.).optional("table_material_base",ComponentParameterKind::Scalar,0.).optional("scattering_index_base",ComponentParameterKind::Scalar,-1.).optional("scattering_material_base",ComponentParameterKind::Scalar,0.).optional("scattering_tolerance",ComponentParameterKind::Scalar,1e-9).optional("chi_tolerance",ComponentParameterKind::Scalar,1e-10);
    d.parameters.enumeration("scattering_table_rows",false,{"target","source"},std::string("target"));return d;
}
std::shared_ptr<MultigroupCrossSections> groupData(const KernelConfig& k,const ContributionContext& c) {
    const auto& names=k.fields.empty()?c.system.equation.fields:k.fields;if(names.empty())throw std::runtime_error("Multigroup material requires fields");
    for(const auto& name:names)validateQuantity({"flux","neutron_flux","1/(m2 s)","Group scalar flux",{"H1"}},name,c.fields);
    SystemConfig parameters;parameters.equation.fields=names;std::ostringstream identity;identity<<std::setprecision(17)<<c.fields.get(names.front()).space().GetMesh()<<'|'<<names.size();
    parameters.parameters = k.parameters;
    // Empty optional table selectors use the table reader's documented defaults.
    for (auto it = parameters.parameters.begin(); it != parameters.parameters.end();) {
        if ((std::holds_alternative<std::string>(it->second) && std::get<std::string>(it->second).empty()) ||
            (it->first == "scattering_index_base" && std::get<double>(it->second) < 0))
            it = parameters.parameters.erase(it);
        else ++it;
    }
    if (std::get<double>(parameters.parameters.at("groups")) < 0)
        parameters.parameters["groups"] = double(names.size());
    identity<<parameterIdentity(k.parameters);
    return c.sharedOwner<MultigroupCrossSections>("multigroup.data|"+identity.str(),[&]{auto data=std::make_shared<MultigroupCrossSections>(loadMultigroupCrossSections(parameters,*c.fields.get(names.front()).space().GetMesh()));if(static_cast<std::size_t>(data->groups)!=names.size())throw std::runtime_error("Multigroup requires one field per group");return data;});
}
}
}
