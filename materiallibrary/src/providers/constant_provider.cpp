#include "nexus/materiallibrary/providers/constant_provider.hpp"
#include <cmath>
#include "nexus/material/scalar_material_response.hpp"
#include <limits>
#include <stdexcept>

namespace Nexus::MaterialLibrary {
namespace {
struct ConstantLaw {
    MFEM_HOST_DEVICE void value(PointInput,PointParameters p,PointOutput y)const{y[0]=p[0];}
    MFEM_HOST_DEVICE void direction(PointInput,PointInput,PointParameters,PointOutput y)const{y[0]=0;}
};
class ConstantProvider final : public PropertyProvider {
public:
    using PropertyProvider::evaluate;
    std::shared_ptr<PropertyProvider> clone() const override { return std::make_shared<ConstantProvider>(*this); }
    std::string name() const override { return "material_library.constant"; }
    bool supports(PropertyExecution execution) const override {
        return execution == PropertyExecution::DeviceNative || execution == PropertyExecution::HostOnly;
    }
    void validateBinding(const PropertyBinding& binding) const override {
        const auto found = binding.parameters.find("value");
        if (found == binding.parameters.end() || !std::isfinite(found->second))
            throw std::runtime_error("material_library.constant requires a finite value");
        const auto unit = binding.parameter_units.find("value");
        if (unit != binding.parameter_units.end() && canonicalUnit(unit->second.text) != canonicalUnit(binding.unit.text))
            throw std::runtime_error("constant value unit does not match property unit");
    }
    std::shared_ptr<ScalarMaterialResponse> scalarResponse(const PropertyBinding& b)const override {
        validateBinding(b);return std::make_shared<ScalarMaterialResponse>(std::vector<QuantityContract>{},QuantityContract{b.key.name,b.key.name,b.unit.text,"Constant scalar property"},ScalarMaterialResponse::Data{localResponse(ConstantLaw{},{b.parameters.at("value")}),dataHash()});
    }
    double evaluate(double, const PropertyBinding& binding) const override {
        validateBinding(binding); return binding.parameters.at("value");
    }
};
}
std::shared_ptr<PropertyProvider> constantProvider() { return std::make_shared<ConstantProvider>(); }
}
