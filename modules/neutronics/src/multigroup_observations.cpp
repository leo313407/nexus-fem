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
using namespace Neutronics;
void registerMultigroupObservations(ComponentRegistry& registry) {
    registry.registerContribution("neutronics.material_diagnostics",[](const KernelConfig& k,const ContributionContext& c){EquationPiece p;auto data=groupData(k,c);p.owner=data;p.data_identities["cross_sections"]=data->identity;p.constant_metrics={{"groups",data->groups},{"materials",data->materials}};double low=std::numeric_limits<double>::infinity(),high=0,scatter=0;for(int m=0;m<data->materials;++m)for(int g=0;g<data->groups;++g){const double removal=data->term(MultigroupMaterialTerm::Removal,g,-1,m);low=std::min(low,removal);high=std::max(high,removal);double outgoing=0;for(int row=0;row<data->groups;++row)if(row!=g)outgoing+=data->scatter(row,g,m);scatter=std::max(scatter,outgoing);}p.constant_metrics["diagnostic_removal_min"]=low;p.constant_metrics["diagnostic_removal_max"]=high;p.constant_metrics["diagnostic_scatter_out_max"]=scatter;return p;},groupDataDescriptor());
}
}
