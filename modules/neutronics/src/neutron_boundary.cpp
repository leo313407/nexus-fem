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

namespace Nexus {
void registerNeutronBoundary(ComponentRegistry& registry) {
    ContributionDescriptor leakage;leakage.description="Neutron partial-current leakage boundary response";leakage.parameters.optional("group",ComponentParameterKind::IndexOrName,std::string("all")).optional("groups",ComponentParameterKind::Vector,std::vector<double>{});
    for(const auto& type:{"vacuum","reflective","albedo"})registry.registerContribution(std::string("boundary.")+type,[type=std::string(type)](const KernelConfig& k,const ContributionContext& c){
        EquationPiece p;const auto& fields=k.fields.empty()?(c.equation?c.equation->fields:c.system.equation.fields):k.fields;
        double alpha=0;if(type=="vacuum")alpha=.5;else if(type=="albedo"){const double r=k.coefficient.value;if(!k.coefficient_name.empty()||!std::isfinite(r)||r<0||r>1)throw std::runtime_error("Neutron albedo requires a reflectivity in [0,1]");alpha=(1-r)/(2*(1+r));}
        auto selected=std::get<std::vector<double>>(k.parameters.at("groups"));if(selected.empty()){const auto& group=k.parameters.at("group");if(auto n=std::get_if<double>(&group))selected.push_back(*n);else {const auto& name=std::get<std::string>(group);if(name=="fast")selected.push_back(0);else if(name=="thermal")selected.push_back(1);else if(name!="all"&&name!="both")throw std::runtime_error("Unknown neutron boundary group: "+name);}}
        for(double group:selected)if(!std::isfinite(group)||group<0||group>=fields.size()||group!=std::floor(group))throw std::runtime_error("Neutron boundary group outside fields");
        for(int g=0;g<static_cast<int>(fields.size());++g)if(selected.empty()||std::find(selected.begin(),selected.end(),g)!=selected.end()){if(alpha==0)continue;Contribution t;t.name=std::to_string(g);t.kind=NumericalTerm::BoundaryMass;t.test_field=t.trial_field=fields[g];t.coefficient=std::make_shared<mfem::ConstantCoefficient>(alpha);p.contributions.push_back(t);}return p;
    },leakage);

}
}
