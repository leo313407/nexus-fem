#include "nexus/materiallibrary/providers/provider_registry.hpp"
#include "nexus/material/scalar_material_response.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace Nexus::MaterialLibrary {
namespace {
struct LinearLaw {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters p,PointOutput y)const {
        const double v=p[0]*(1+p[2]*(x[0]-p[1]));y[0]=(x[0]>=p[3]&&x[0]<=p[4]&&v>=p[5]&&v<=p[6])?v:NAN;
    }
    MFEM_HOST_DEVICE void direction(PointInput,PointInput dx,PointParameters p,PointOutput y)const{y[0]=p[0]*p[2]*dx[0];}
};
class LinearTemperatureProvider final : public PropertyProvider {
public:
    using PropertyProvider::evaluate;
    LinearTemperatureProvider(std::string name, bool staged) : name_(std::move(name)), staged_(staged) {}
    std::shared_ptr<PropertyProvider> clone() const override { return std::make_shared<LinearTemperatureProvider>(*this); }
    std::string name() const override { return name_; }
    std::vector<StateDependency> dependencies() const override { return {{{"temperature", 1}, {"K"}}}; }
    bool supports(PropertyExecution execution) const override { return staged_ ? execution == PropertyExecution::HostStaged : execution == PropertyExecution::DeviceNative || execution == PropertyExecution::HostStaged; }
    bool supportsStaging(HostStagingPoint point) const override { return staged_ ? point == HostStagingPoint::AcceptedStep : true; }
    void validateBinding(const PropertyBinding& binding) const override {
        for (const auto* p : {"reference_value", "reference_temperature", "temperature_coefficient"})
            if (!binding.parameters.count(p) || !std::isfinite(binding.parameters.at(p)))
                throw std::runtime_error("linear-temperature provider requires finite parameter: " + std::string(p));
        for (const auto& [parameter, unit] : binding.parameter_units) {
            const std::string expected = parameter == "reference_value" ? canonicalUnit(binding.unit.text)
                : parameter == "temperature_coefficient" ? "1/K" : "K";
            if (canonicalUnit(unit.text) != expected) throw std::runtime_error("Invalid provider parameter unit: " + parameter);
        }
        const auto lower = binding.parameters.find("temperature_min"), upper = binding.parameters.find("temperature_max");
        const double reference_temperature = binding.parameters.at("reference_temperature");
        if (lower != binding.parameters.end() && upper != binding.parameters.end() && lower->second > upper->second)
            throw std::runtime_error("Invalid temperature association range");
        if (lower != binding.parameters.end() && lower->second >= reference_temperature)
            throw std::runtime_error("Temperature reference must lie inside provider range");
        if (upper != binding.parameters.end() && upper->second <= reference_temperature)
            throw std::runtime_error("Temperature reference must lie inside provider range");
    }
    std::shared_ptr<ScalarMaterialResponse> scalarResponse(const PropertyBinding& b)const override {
        if(staged_)return {};validateBinding(b);const double lim=std::numeric_limits<double>::max();
        const auto value=[&](const char* key,double fallback){const auto i=b.parameters.find(key);return i==b.parameters.end()?fallback:i->second;};
        const std::array<double,5> p={b.parameters.at("reference_value"),b.parameters.at("reference_temperature"),b.parameters.at("temperature_coefficient"),value("temperature_min",-lim),value("temperature_max",lim)};
        return std::make_shared<ScalarMaterialResponse>(std::vector<QuantityContract>{{"temperature","temperature","K","Material temperature"}},
            QuantityContract{b.key.name,b.key.name,b.unit.text,"Scalar property"},ScalarMaterialResponse::Data{localResponse(LinearLaw{},
                {p[0],p[1],p[2],p[3],p[4],b.valid_range?b.valid_range->minimum:-lim,b.valid_range?b.valid_range->maximum:lim}),dataHash()});
    }
    double evaluate(double temperature, const PropertyBinding& binding) const override {
        const auto& p = binding.parameters;
        const auto lower = p.find("temperature_min"), upper = p.find("temperature_max");
        if (lower != p.end() && temperature < lower->second) throw std::runtime_error("Temperature below provider range");
        if (upper != p.end() && temperature > upper->second) throw std::runtime_error("Temperature above provider range");
        const double value = p.at("reference_value") * (1.0 + p.at("temperature_coefficient") * (temperature - p.at("reference_temperature")));
        if (!std::isfinite(value)) throw std::runtime_error("linear-temperature provider returned non-finite value");
        return value;
    }
private: std::string name_; bool staged_ = false;
};
}
std::shared_ptr<PropertyProvider> linearTemperatureProvider(bool staged){return std::make_shared<LinearTemperatureProvider>(staged?"material_library.staged_linear_temperature":"material_library.linear_temperature",staged);}
}
