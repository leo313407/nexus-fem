#include "nexus/equation/equation_composition.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/field/field_registry.hpp"
namespace Nexus {
namespace {
struct AdvectiveHeat {
    int dimension;
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const {y[0]=0;for(int d=0;d<dimension;++d)y[0]+=x[d]*x[dimension+d];}
    MFEM_HOST_DEVICE void direction(PointInput x,PointInput dx,PointParameters,PointOutput y)const {y[0]=0;for(int d=0;d<dimension;++d)y[0]+=dx[d]*x[dimension+d]+x[d]*dx[dimension+d];}
};
}
void registerAdvectiveHeatContribution(ComponentRegistry& registry) {
    ContributionDescriptor descriptor;descriptor.description="Temperature advection by a scalar RT vector field";
    descriptor.ports={{{"temperature","temperature","K","Advected temperature",{"H1"},1},"output"},{{"velocity","","","Advection velocity",{"RT"},1},"input"}};
    registry.registerContribution("thermal.advection",[](const KernelConfig& k,const ContributionContext& c){const auto temperature=k.bindings.at("temperature").field;const int dim=c.fields.get(temperature).space().GetMesh()->SpaceDimension();
        LocalContribution term;term.test_field=temperature;term.tests={{EvaluationChannel::Value}};
        for(int d=0;d<dim;++d)term.reads.push_back(contributionRead(k,"temperature",EvaluationChannel::Gradient,d));
        for(int d=0;d<dim;++d){term.reads.push_back(contributionRead(k,"velocity",EvaluationChannel::Value,d));term.nonlinear_pairs.push_back({d,dim+d});}
        term.response=localResponse(AdvectiveHeat{dim});EquationPiece p;p.local_contributions.push_back(std::move(term));return p;
    },descriptor);
}
} // namespace Nexus
