#pragma once
#include "nexus/Function.hpp"
#include "nexus/registry/component_registry.hpp"
namespace Nexus::Authoring {
template<class T> struct FunctionFormula {
    T formula;
    MFEM_HOST_DEVICE double operator()(ScalarFunctionPoint point) const { return formula.value(point); }
};
template<class T> void registerFunction(ComponentRegistry& registry, const std::string& name) {
    static_assert(std::is_base_of<ScalarFunction,T>::value, "Expected a ScalarFunction");
    const auto schema = T::validParams();
    if (!schema.inputs().empty() || !schema.materials().empty())
        throw std::runtime_error("A prescribed Function cannot read unknown fields or materials");
    registry.registerCoefficient(name, [schema,name](const CoefficientConfig& config, mfem::FiniteElementSpace&,
        Field&, CouplingGraph&, const std::string&) {
        ComponentParameters values;
        for (const auto& x : config.parameters) values[x.first] = x.second;
        return std::make_unique<DeviceFunctionScalarCoefficient<FunctionFormula<T>>>(FunctionFormula<T>{T(schema.resolved(values))},std::map<std::string,std::string>{{name,schema.checkpointRevision()}});
    });
}
}
