#include "nexus/material/scalar_material_response.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/material/material_runtime.hpp"
#include <cstdlib>
namespace Nexus {
namespace {
class IdentityConstant final:public PropertyProvider {
public:
    explicit IdentityConstant(std::string name):name_(std::move(name)) {}
    std::shared_ptr<PropertyProvider> clone()const override{return std::make_shared<IdentityConstant>(*this);}
    std::string name()const override{return name_;}
    std::string dataHash()const override {
        const char* revision=std::getenv("NEXUS_TEST_USED_REVISION");
        return name_+"@"+(revision?revision:"1");
    }
    bool supports(PropertyExecution x)const override{return x==PropertyExecution::DeviceNative;}
    struct Law {
        MFEM_HOST_DEVICE void value(PointInput,PointParameters p,PointOutput y)const{y[0]=p[0];}
        MFEM_HOST_DEVICE void direction(PointInput,PointInput,PointParameters,PointOutput y)const{y[0]=0.;}
    };
    std::shared_ptr<ScalarMaterialResponse> scalarResponse(const PropertyBinding& b)const override {
        return std::make_shared<ScalarMaterialResponse>(std::vector<QuantityContract>{},QuantityContract{b.key.name,b.key.name,b.unit.text,"Test constant"},ScalarMaterialResponse::Data{localResponse(Law{},{b.parameters.at("value")}),dataHash()});
    }
    double evaluate(double,const PropertyBinding& b)const override{return b.parameters.at("value");}
private:std::string name_;
};
}
void registerMaterialIdentityQualification(ComponentRegistry& registry) {
    auto& providers=registry.materialRuntime()->providers;
    providers.add(std::make_shared<IdentityConstant>("identity.used"));
    if(std::getenv("NEXUS_TEST_UNUSED_PROVIDER"))providers.add(std::make_shared<IdentityConstant>("identity.unused"));
}
}
