#include "nexus/material/material_property_coefficient.hpp"
#include "nexus/material/scalar_material_response.hpp"
#include <cmath>
#include <stdexcept>

namespace Nexus {
namespace {
void gather(int n,int channel,const int* selected,const double* source,double* target) {
    mfem::forall(n,[=] MFEM_HOST_DEVICE(int i){target[channel*n+i]=source[selected[i]];});
}
void scatter(int n,const int* selected,const double* value,double* output,double* bad,bool positive,double lo,double hi) {
    mfem::forall(n,[=] MFEM_HOST_DEVICE(int i){const double v=value[i];
        if(!(v==v)||fabs(v)>1.e300||(positive&&v<=0.)||v<lo||v>hi)bad[i]=1.;output[selected[i]]=v;});
}
}

std::size_t MaterialPropertyCoefficient::projectScalarResponses(
    const std::map<std::string,std::shared_ptr<ScalarMaterialResponse>>& responses) {
    std::size_t evaluated = 0;
    std::map<StateKey,std::unique_ptr<mfem::QuadratureFunction>> projected;
    const bool positive = catalog_.descriptors().property(key_).strictly_positive;
    for (const auto& entry : responses) {
        const auto& name = entry.first;
        const auto& response = *entry.second;
        const auto dependencies = binding_providers_.at(name)->dependencies();
        if (dependencies.size() != response.inputs().size())
            throw std::runtime_error("Material response and provider dependencies disagree: " + name);
        // Evaluate only this material's points: another region may have a
        // disjoint validity range, so evaluating everywhere then masking is wrong.
        mfem::Array<int> indices, attributes;
        for (int e = 0; e < target_space_.GetMesh()->GetNE(); ++e) {
            if (region_map_.materialNames()[region_map_.slotForElement(e)] != name) continue;
            for (int q = 0; q < qspace_->GetIntRule(e).GetNPoints(); ++q) {
                indices.Append(qspace_->Offset(e)+q);
                attributes.Append(target_space_.GetMesh()->GetAttribute(e));
            }
        }
        const int n = indices.Size();
        if (!n) continue;
        mfem::Vector input(n*dependencies.size()), values, invalid(n);
        input.UseDevice(true); invalid.UseDevice(true); invalid = 0.;
        const int* selected = indices.Read();
        for (int channel = 0; channel < static_cast<int>(dependencies.size()); ++channel) {
            const auto& dependency = dependencies[channel];
            const auto& declared = response.inputs()[channel];
            if (declared.name != dependency.key.name || canonicalUnit(declared.unit) != canonicalUnit(dependency.unit.text))
                throw std::runtime_error("Material response input contract differs from provider: " + name);
            auto& field = projected[dependency.key];
            if (!field) {
                if (!states_) throw std::runtime_error("Material response requires its declared state store");
                field = std::make_unique<mfem::QuadratureFunction>(*qspace_);
                states_->project(dependency.key, *field); ++metrics_.state_projection_count;
                ++metrics_.device_state_uploads;
            }
            const auto* source = field->Read(); auto* target = input.ReadWrite();
            gather(n,channel,selected,source,target);
        }
        // Accepted values require no current-direction derivatives. This is
        // precisely the same physical response consumed by material linearization.
        response.data().response->evaluate(input,nullptr,n,1,attributes,1,values);
        const auto* value = values.Read(); auto* output = data_.ReadWrite();
        auto* bad = invalid.ReadWrite();
        const auto& binding=catalog_.get(name).properties.at(key_);
        scatter(n,selected,value,output,bad,positive,binding.valid_range?binding.valid_range->minimum:-1.e300,
            binding.valid_range?binding.valid_range->maximum:1.e300);
        ++metrics_.device_control_flag_downloads;
        if (invalid.Max()!=0.) throw std::runtime_error("Scalar material response failed value validation: " + name);
        evaluated += n;
    }
    return evaluated;
}
} // namespace Nexus
