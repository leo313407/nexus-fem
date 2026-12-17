#pragma once
#include "nexus/Boundary.hpp"
#include "nexus/authoring/detail/function_registration.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/field/field_registry.hpp"
namespace Nexus::Authoring {
template<class T> void registerBoundary(ComponentRegistry& registry,const std::string& name) {
    static_assert(std::is_base_of<DirichletValue,T>::value || std::is_base_of<NeumannFlux,T>::value || std::is_base_of<RobinCoefficient,T>::value,"Expected prescribed scalar boundary type");
    const auto schema=T::validParams();
    if(!schema.inputs().empty()||!schema.materials().empty())throw std::runtime_error("Prescribed boundary cannot read unknown fields or materials");
    ContributionDescriptor descriptor;descriptor.description=schema.description();descriptor.parameters=schema.schema();
    registry.registerContribution(name,[schema,name](const KernelConfig& k,const ContributionContext& c) {
        const auto& field=c.fields.get(k.test_field);
        if(field.descriptor().family!="H1"||field.descriptor().components!=1)throw std::runtime_error("Prescribed scalar boundary requires scalar H1");
        using Coefficient=DeviceFunctionScalarCoefficient<FunctionFormula<T>>;
        auto owner=std::make_shared<Coefficient>(FunctionFormula<T>{T(schema.resolved(k.parameters))},std::map<std::string,std::string>{{name,schema.checkpointRevision()}});
        auto value=std::shared_ptr<mfem::Coefficient>(owner,&owner->coefficient());
        EquationPiece piece;piece.owner=owner;piece.formula_revisions[name]=schema.checkpointRevision();
        piece.prepare=[owner](double time){owner->setTime(time);};
        piece.checkpoint=[owner]{const double time=owner->coefficient().GetTime();return stateSnapshot([owner,time]{owner->setTime(time);});};
        if constexpr(std::is_base_of<DirichletValue,T>::value) {
            EssentialCondition b;b.field=k.test_field;b.attributes=k.attributes;b.coefficient=value;piece.essential.push_back(std::move(b));
        } else {
            Contribution term;term.test_field=k.test_field;term.attributes=k.attributes;term.coefficient=value;term.time_dependent=true;
            if constexpr(std::is_base_of<NeumannFlux,T>::value) {term.kind=NumericalTerm::BoundarySource;term.diagnostic_group="boundary_flux";}
            else {term.kind=NumericalTerm::BoundaryMass;term.trial_field=k.test_field;term.diagnostic_group="boundary_loss";}
            piece.contributions.push_back(std::move(term));
        }
        return piece;
    },descriptor);
}
}
