#include "nexus/neutronics/FissionHeat.hpp"
#include <nexus/Components.hpp>
namespace Nexus {
namespace {
struct HeatSource {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const {y[0]=-x[0];}
    MFEM_HOST_DEVICE void direction(PointInput,PointInput dx,PointParameters,PointOutput y)const {y[0]=-dx[0];}
};
}
void registerNeutronCouplingContributions(ComponentRegistry& registry) {
    const auto schema=Neutronics::FissionHeat::validParams();
    ContributionDescriptor descriptor;descriptor.description=schema.description();descriptor.parameters=schema.schema();
    for(const auto& input:schema.inputs())descriptor.ports.push_back({input,"input",true,true});
    registry.registerContribution("neutronics.fission_heat",[](const KernelConfig& k,const ContributionContext& c) {
        const auto field=k.test_field.empty()?k.bindings.at("temperature").field:k.test_field;
        validateQuantity({"thermal_test","temperature","K","Thermal test",{"H1"}},field,c.fields);
        auto material=Components::materialResponse<Neutronics::FissionHeat>("neutronics.fission_heat",k.parameters);
        LocalContribution term;term.test_field=field;term.tests={{EvaluationChannel::Value}};
        term.affine=true;term.response=localResponse(HeatSource{});
        term.materials={bindScalarMaterial("fission_heat",material,k.material_state.empty()?k.bindings:k.material_state,
            c.fields)};
        EquationPiece piece;piece.local_contributions.push_back(std::move(term));return piece;
    },descriptor);
}
}
