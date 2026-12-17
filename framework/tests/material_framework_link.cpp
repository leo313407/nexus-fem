#include "nexus/material/scalar_material_response.hpp"
// Intentionally links ONLY Nexus::Framework. No material library/domain headers.
#include "nexus/material/material.hpp"
#include <iostream>
class GenericConstant final : public Nexus::PropertyProvider {
public:
    using Nexus::PropertyProvider::evaluate;
    GenericConstant(std::string name="external.scalar",std::string version="1",std::string hash="data-1")
        : name_(std::move(name)),version_(std::move(version)),hash_(std::move(hash)) {}
    std::shared_ptr<PropertyProvider> clone() const override {return std::make_shared<GenericConstant>(*this);}
    std::string name() const override {return name_;}
    std::string version() const override {return version_;}
    std::string dataHash() const override {return hash_;}
    bool supports(Nexus::PropertyExecution x) const override {return x==Nexus::PropertyExecution::DeviceNative;}
    struct Law {
        MFEM_HOST_DEVICE void value(Nexus::PointInput,Nexus::PointParameters p,Nexus::PointOutput y)const{y[0]=p[0];}
        MFEM_HOST_DEVICE void direction(Nexus::PointInput,Nexus::PointInput,Nexus::PointParameters,Nexus::PointOutput y)const{y[0]=0.;}
    };
    std::shared_ptr<Nexus::ScalarMaterialResponse> scalarResponse(const Nexus::PropertyBinding& b)const override {
        return std::make_shared<Nexus::ScalarMaterialResponse>(std::vector<Nexus::QuantityContract>{},Nexus::QuantityContract{b.key.name,b.key.name,b.unit.text,"Test constant"},Nexus::ScalarMaterialResponse::Data{Nexus::localResponse(Law{},{b.parameters.at("value")}),dataHash()});
    }
    double evaluate(double,const Nexus::PropertyBinding& b) const override {return b.parameters.at("value");}
private:
    std::string name_,version_,hash_;
};
template<class F> void rejects(F f,const std::string& expected) {
    try {f();} catch (const std::exception& e) {
        if (std::string(e.what()).find(expected)!=std::string::npos) return;
        throw;
    }
    throw std::runtime_error("Missing rejection: "+expected);
}
int main(int argc,char**argv) {
    try {
        Nexus::RuntimeContext runtime(argc,argv,"cpu","round_robin_shared");
        Nexus::PropertyProviderRegistry p;
        p.descriptors.add(Nexus::PropertyDescriptor{{"generic_scalar",2},{"1"}});
        rejects([&]{p.resolve({"material_library","constant","1"});},"Unknown material property provider");
        p.add(std::make_shared<GenericConstant>());
        p.add(std::make_shared<GenericConstant>()); // Identical registration is idempotent.
        rejects([&]{p.add(std::make_shared<GenericConstant>("external.scalar","1","other-data"));},"Conflicting");
        Nexus::PropertyProviderRegistry ambiguous;
        ambiguous.add(std::make_shared<GenericConstant>());
        ambiguous.add(std::make_shared<GenericConstant>("another.scalar"));
        rejects([&]{ambiguous.resolve({"","scalar","1"});},"Ambiguous");
        ambiguous.add(std::make_shared<GenericConstant>("external.scalar","2"));
        rejects([&]{ambiguous.resolve({"external","scalar",""});},"Ambiguous");
        if (ambiguous.resolve({"external","scalar","2"})->version()!="2")
            throw std::runtime_error("Explicit library/version resolution failed");
        Nexus::MaterialCatalog catalog(&p.descriptors);
        Nexus::MaterialDefinition d;d.id=d.name="generic";
        Nexus::PropertyBinding b;b.key={"generic_scalar",2};b.unit={"1"};b.provider={"external","scalar",""};b.parameters={{"value",7.}};
        d.properties.emplace(b.key,b);catalog.add(d);
        mfem::Mesh mesh=mfem::Mesh::MakeCartesian2D(1,1,mfem::Element::QUADRILATERAL);
        mfem::H1_FECollection fec(1,2);mfem::FiniteElementSpace fes(&mesh,&fec);
        Nexus::RegionMaterialMap map(mesh,"generic",{{"generic",{1}}},{"generic"},MPI_COMM_SELF);
        Nexus::MaterialPropertyCoefficient coefficient(fes,catalog,p,map,nullptr,{"generic_scalar",2},&runtime);
        coefficient.prepare();
        if (coefficient.data().Min()!=7.) throw std::runtime_error("generic provider failed");
        std::cout<<"Framework-only link, external descriptor/provider registration and execution passed\n";
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
