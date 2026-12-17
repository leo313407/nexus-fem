#pragma once
#include "nexus/equation/local_response.hpp"
#include "nexus/equation/field_read.hpp"
#include "nexus/config/case_config.hpp"
#include <map>
#include <optional>

namespace Nexus {
class FieldRegistry;
class MaterialRuntime;
struct LocalContribution;

// A finite scalar material response. Formula and analytic direction kernels
// are instantiated by the material author; the platform never selects a law.
class ScalarMaterialResponse {
public:
    struct Data { std::shared_ptr<const LocalResponse> response; std::string identity; std::map<std::string,std::string> formula_revisions; };
    ScalarMaterialResponse(std::vector<QuantityContract> inputs, QuantityContract output,
        Data, DerivativeCapability = DerivativeCapability::Analytic);
    const std::vector<QuantityContract>& inputs() const { return inputs_; }
    const QuantityContract& output() const { return output_; }
    DerivativeCapability derivative() const { return derivative_; }
    const Data& data() const { return data_; }
    std::uint64_t revision() const;
    Data checkpoint() const;
    void replace(Data); // explicit data edit or restoration, always advances revision
    std::shared_ptr<ScalarMaterialResponse> frozen() const;
private:
    std::vector<QuantityContract> inputs_;
    QuantityContract output_;
    Data data_;
    DerivativeCapability derivative_;
    std::uint64_t revision_ = 1;
};

struct MaterialInputBinding {
    FieldRead read;
    std::optional<double> value;
};
struct MaterialUse {
    std::string name;
    std::shared_ptr<ScalarMaterialResponse> material;
    std::map<std::string, MaterialInputBinding> inputs;
};

void validateQuantity(const QuantityContract&, const std::string& field,
                      const FieldRegistry&);
MaterialUse bindScalarMaterial(std::string name, std::shared_ptr<ScalarMaterialResponse>,
    const std::map<std::string, MaterialStateConfig>&, const FieldRegistry&);
MaterialUse bindScalarProperty(const SystemConfig&, const std::string& property,
    const std::string& target_field, const MaterialRuntime&, const FieldRegistry&, bool boundary = false);
std::shared_ptr<ScalarMaterialResponse> regionalScalarMaterial(
    std::vector<std::shared_ptr<ScalarMaterialResponse>>, const std::vector<int>& element_slots);

std::string materialUseIdentity(const MaterialUse&);
std::vector<FieldRead> materialFieldReads(const LocalContribution&);
LocalContribution lowerMaterialContribution(LocalContribution, const FieldRegistry&);
}
