#pragma once
#include "nexus/authoring/detail/point_formula.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/material/material_runtime.hpp"
#include "nexus/material/material_unit.hpp"
#include <algorithm>
namespace Nexus::Authoring {
template<class T> std::shared_ptr<ScalarMaterialResponse> response(
    const std::string& name, const Parameters& schema, const ComponentParameters& values) {
    static_assert(std::is_trivially_copyable<T>::value,
                  "Point objects contain scalar parameters and input handles, not host owners");
    const auto resolved = schema.resolved(values);
    std::shared_ptr<const LocalResponse> point;
    if constexpr (HasDirection<T>::value) point = localResponse(Formula<T>{T(resolved)});
    else point = valueOnlyResponse(Formula<T>{T(resolved)});
    return std::make_shared<ScalarMaterialResponse>(schema.inputs(), schema.output(),
        ScalarMaterialResponse::Data{point, name + "@" + schema.formulaRevision() + "|" + parameterIdentity(schema.schema().resolve(values)), {{name,schema.checkpointRevision()}}},
        HasDirection<T>::value ? DerivativeCapability::Analytic : DerivativeCapability::Unavailable);
}

// Compatibility with the existing material catalog is internal to the SDK.
// All values, dependencies and analytic directions come from the one declaration.
template<class T> class Provider final : public PropertyProvider {
public:
    explicit Provider(std::string name) : name_(std::move(name)), schema_(T::validParams()) {}
    std::shared_ptr<PropertyProvider> clone() const override { return std::make_shared<Provider>(*this); }
    std::string name() const override { return name_; }
    std::string dataHash() const override { return name_ + "@" + schema_.formulaRevision(); }
    bool supports(PropertyExecution e) const override { return e == PropertyExecution::DeviceNative || e == PropertyExecution::HostStaged || e == PropertyExecution::HostOnly; }
    bool supportsProperty(PropertyKey key, const std::string& phase) const override {
        return key == PropertyKey{schema_.output().quantity, 1} && std::find(schema_.phases().begin(), schema_.phases().end(), phase) != schema_.phases().end();
    }
    std::vector<StateDependency> dependencies() const override {
        std::vector<StateDependency> result;
        for (const auto& input : schema_.inputs()) result.push_back({{input.name, 1}, {input.unit}});
        return result;
    }
    ComponentParameters parameters(const PropertyBinding& binding) const {
        ComponentParameters values;
        for (const auto& item : binding.parameters) {
            auto definition = schema_.schema().definitions().find(item.first);
            if (definition == schema_.schema().definitions().end())
                throw std::runtime_error("Unknown material parameter: " + item.first);
            auto unit = binding.parameter_units.find(item.first);
            if (unit == binding.parameter_units.end() ||
                canonicalUnit(unit->second.text) != canonicalUnit(definition->second.unit))
                throw std::runtime_error("Material parameter unit mismatch: " + item.first);
            values[item.first] = item.second;
        }
        return schema_.schema().resolve(values);
    }
    void validateBinding(const PropertyBinding& binding) const override { (void)T(schema_.resolved(parameters(binding))); }
    std::shared_ptr<ScalarMaterialResponse> scalarResponse(const PropertyBinding& binding) const override {
        return response<T>(name_, schema_, parameters(binding));
    }
    double evaluate(double value, const PropertyBinding& binding) const override {
        if (schema_.inputs().size() > 1)
            throw std::runtime_error("Material needs its named input states: " + name_);
        const auto law = scalarResponse(binding);
        double result = 0;
        law->data().response->evaluatePoint(&value, 0, 1, &result);
        return result;
    }
    double evaluate(const std::map<StateKey, double>& states, const PropertyBinding& binding) const override {
        std::vector<double> input;
        for (const auto& q : schema_.inputs()) input.push_back(states.at({q.name, 1}));
        double result = 0;
        scalarResponse(binding)->data().response->evaluatePoint(input.data(), 0, 1, &result);
        return result;
    }
private:
    std::string name_;
    Parameters schema_;
};

template<class T> void registerMaterial(ComponentRegistry& registry, const std::string& name) {
    const auto schema = T::validParams();
    if (!schema.materials().empty()) throw std::runtime_error("Nested materials are not supported by ScalarMaterial");
    if (schema.output().name.empty()) throw std::runtime_error("Material must declare its output: " + name);
    for (std::size_t i = 0; i < schema.inputs().size(); ++i)
        if (schema.isGradient(i)) throw std::runtime_error("ScalarMaterial inputs are field values, not gradients");
    if (!registry.materialRuntime()) throw std::runtime_error("Material registration requires a material runtime");
    auto& runtime = *registry.materialRuntime();
    PropertyDescriptor descriptor{
        {schema.output().quantity, 1}, {schema.output().unit}, 0, std::set<std::string>(schema.phases().begin(), schema.phases().end()),
        schema.positive(), schema.description()};
    if(runtime.providers.descriptors.contains(descriptor.key)) {
        const auto& existing=runtime.providers.descriptors.property(descriptor.key);
        if(canonicalUnit(existing.unit.text)!=canonicalUnit(descriptor.unit.text)||existing.strictly_positive!=descriptor.strictly_positive||
           !std::includes(existing.phases.begin(),existing.phases.end(),descriptor.phases.begin(),descriptor.phases.end()))
            throw std::runtime_error("Material property declaration conflicts with registered quantity: "+descriptor.key.name);
    } else runtime.providers.descriptors.add(std::move(descriptor));
    for (const auto& q : schema.inputs())
        runtime.providers.descriptors.add(StateDescriptor{{q.name, 1}, {q.unit}});
    runtime.providers.add(std::make_shared<Provider<T>>(name));
}

}
