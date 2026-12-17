#pragma once
#include "nexus/Kernel.hpp"
#include "nexus/Material.hpp"
#include "nexus/Function.hpp"
#include "nexus/Boundary.hpp"
#include "nexus/authoring/detail/boundary_registration.hpp"
#include "nexus/authoring/detail/registration.hpp"

namespace Nexus {
// This object exists only while the application's objects are registered.
class Components {
public:
    explicit Components(ComponentRegistry& registry) : registry_(registry) {}
    template<class T> void kernel(const std::string& name) {
        static_assert(std::is_base_of<ValueKernel, T>::value || std::is_base_of<FluxKernel, T>::value, "Expected a ValueKernel or FluxKernel");
        Authoring::registerKernel<T>(registry_, name);
    }
    template<class T> void material(const std::string& name) {
        static_assert(std::is_base_of<ScalarMaterial, T>::value, "Expected a ScalarMaterial");
        Authoring::registerMaterial<T>(registry_, name);
    }
    template<class T> void functional(const std::string& name) {
        static_assert(std::is_base_of<ValueKernel,T>::value || std::is_base_of<BoundaryFluxKernel,T>::value,
                      "A functional supplies a scalar volume/face value or an outward boundary flux");
        Authoring::registerKernel<T>(registry_,name,true);
    }
    template<class T> void boundary(const std::string& name) {
        if constexpr (std::is_base_of<BoundaryFluxKernel,T>::value ||
                      std::is_base_of<BoundaryValueKernel,T>::value)
            Authoring::registerKernel<T>(registry_,"boundary."+name);
        else Authoring::registerBoundary<T>(registry_,"boundary."+name);
    }
    template<class T> void function(const std::string& name) {
        Authoring::registerFunction<T>(registry_, name);
    }
    template<class T> static std::shared_ptr<ScalarMaterialResponse> materialResponse(
        const std::string& name, const ComponentParameters& values) {
        return Authoring::response<T>(name, T::validParams(), values);
    }
    // Advanced property-family declaration; normal authors use diffusion(name, quantity, unit, property).
    struct ScalarProperty {
        std::string property, input, quantity, unit;
        ComponentParameterSchema parameters;
        std::function<std::shared_ptr<ScalarMaterialResponse>(const ComponentParameters&)> inline_value;
    };
    void diffusion(const std::string& name, ScalarProperty property);
    void vectorMass(const std::string& name, ScalarProperty property, const std::vector<QuantityContract>& inputs = {});
    void propertyObservation(const std::string& name, ScalarProperty property);
    // Standard weak structure; material choice remains in YAML.
    void diffusion(const std::string& name, const std::string& quantity,
                   const std::string& unit, const std::string& property);
private:
    ComponentRegistry& registry_;
};
} // namespace Nexus
