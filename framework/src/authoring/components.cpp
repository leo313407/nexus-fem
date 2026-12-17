#include "nexus/Components.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/equation/scalar_product.hpp"

namespace Nexus {
namespace {
struct PropertyValue {
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters, PointOutput y) const { y[0]=x[0]; }
    MFEM_HOST_DEVICE void direction(PointInput, PointInput dx, PointParameters, PointOutput y) const { y[0]=dx[0]; }
};
struct VectorPropertyProduct {
    int dimension;
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const {
        for(int d=0;d<dimension;++d)y[d]=x[dimension]*x[d];
    }
    MFEM_HOST_DEVICE void direction(PointInput x,PointInput dx,PointParameters,PointOutput y)const {
        for(int d=0;d<dimension;++d)y[d]=dx[dimension]*x[d]+x[dimension]*dx[d];
    }
};
void registerPropertyTerm(ComponentRegistry& registry, const std::string& name,
                          Components::ScalarProperty spec, bool observe, bool vector=false, const std::vector<QuantityContract>& inputs={}) {
    ContributionDescriptor descriptor;
    descriptor.description = observe ? "Accepted scalar property observation" : (vector ? "Scalar material times RT field, paired with RT test" : "Scalar material times gradient, paired with test gradient");
    descriptor.parameters=spec.parameters;
    for(const auto& q:inputs)descriptor.ports.push_back({q,"input",true,false});
    descriptor.ports.push_back({{spec.input,spec.quantity,spec.unit,"Unknown field",{vector?"RT":"H1"}},"output"});
    registry.registerContribution(name,[spec,observe,vector](const KernelConfig& config,const ContributionContext& context) {
        const auto field=config.bindings.at(spec.input).field;
        auto binding=context.system;
        if(!config.material_map.empty())binding.material_map=config.material_map;
        if(!config.material_state.empty())binding.material_state=config.material_state;
        if(binding.material_state.empty())for(const auto& b:config.bindings)if(b.first!=spec.input)binding.material_state[b.first]=b.second;
        const auto identity=spec.property+"|"+field+"|"+binding.material_map+"|"+
            parameterIdentity(config.parameters)+bindingIdentity(binding.material_state);
        auto use=context.sharedOwner<MaterialUse>(identity,[&] {
            if(!binding.material_map.empty()) {
                if(!context.components.materialRuntime())throw std::runtime_error("Material runtime is required");
                return std::make_shared<MaterialUse>(bindScalarProperty(binding,spec.property,field,
                    *context.components.materialRuntime(),context.fields));
            }
            if(!spec.inline_value)throw std::runtime_error("Missing material_map for "+spec.property);
            auto response=spec.inline_value(config.parameters);
            return std::make_shared<MaterialUse>(bindScalarMaterial(spec.property,response,binding.material_state,
                context.fields));
        });
        LocalContribution term;term.test_field=config.test_field.empty()?field:config.test_field;
        if(term.test_field!=field)throw std::runtime_error("Material contribution row must match its field");
        term.affine=true;term.materials={*use};
        EquationPiece piece;piece.owner=use;
        if(observe) {
            term.tests={{EvaluationChannel::Value}};term.response=localResponse(PropertyValue{});
            piece.accepted_metrics[""]=std::move(term);
        } else {
            const int dimension=context.fields.get(field).space().GetMesh()->SpaceDimension();
            for(int d=0;d<dimension;++d) {
                term.reads.push_back(contributionRead(config,spec.input,vector?EvaluationChannel::Value:EvaluationChannel::Gradient,d));
                term.tests.push_back({vector?EvaluationChannel::Value:EvaluationChannel::Gradient,d});
            }
            term.response=vector?localResponse(VectorPropertyProduct{dimension}):scalarGradientProductResponse(dimension);
            piece.local_contributions.push_back(std::move(term));
        }
        return piece;
    },descriptor);
}
}
void Components::diffusion(const std::string& name,const std::string& quantity,
                           const std::string& unit,const std::string& property) {
    diffusion(name,{property,"field",quantity,unit,{},{}});
}
void Components::diffusion(const std::string& name,ScalarProperty property) {
    registerPropertyTerm(registry_,name,std::move(property),false);
}
void Components::vectorMass(const std::string& name,ScalarProperty property,const std::vector<QuantityContract>& inputs) {
    registerPropertyTerm(registry_,name,std::move(property),false,true,inputs);
}
void Components::propertyObservation(const std::string& name,ScalarProperty property) {
    registerPropertyTerm(registry_,name,std::move(property),true);
}
} // namespace Nexus
