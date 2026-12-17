#include "nexus/equation/equation_composition.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/field/field_registry.hpp"
#include <cmath>
namespace Nexus {
// A single delayed group. Each item has one weak term; beta and lambda are
// physical data, while BDF/history, assembly and constraints stay in the platform.
void registerPrecursorContributions(ComponentRegistry& registry) {
    for(const auto* label:{"storage","decay","birth","emission"}) {
        const std::string role=label;
        ContributionDescriptor schema;schema.description="Delayed-neutron precursor "+role;
        if(role=="birth")schema.parameters.required("beta",ComponentParameterKind::Scalar)
            .describe("beta","Delayed fraction multiplying nuSigma_f phi","1");
        if(role=="decay"||role=="emission")schema.parameters.required("lambda",ComponentParameterKind::Scalar)
            .describe("lambda","Decay constant, not half-life","1/s");
        if(role=="emission")schema.parameters.optional("spectrum",ComponentParameterKind::Scalar,1.)
            .describe("spectrum","Delayed emission fraction for this target group","1");
        if(role=="birth")schema.parameters.optional("values",ComponentParameterKind::Vector,std::vector<double>{})
            .describe("values","Regional nu-fission cross sections in the input length convention","1/length");
        registry.registerContribution("neutronics.precursor."+role,[role](const KernelConfig& k,const ContributionContext& c) {
            if(k.test_field.empty()||k.trial_field.empty())throw std::runtime_error("Precursor item requires test_field and trial_field");
            auto check=[&](const std::string& field,bool precursor) {
                validateQuantity(precursor?QuantityContract{"precursor","neutron_precursor_density","1/m3","Precursor number density",{"L2"}}:
                    QuantityContract{"flux","neutron_flux","1/(m2 s)","Scalar group flux",{"H1"}},field,c.fields);
            };
            check(k.test_field,role!="emission");check(k.trial_field,role!="birth");
            if((role=="storage"||role=="decay")&&k.test_field!=k.trial_field)
                throw std::runtime_error("Precursor storage/decay must act on its own density");
            if(c.fields.get(k.test_field).space().GetMesh()!=c.fields.get(k.trial_field).space().GetMesh())
                throw std::runtime_error("Precursor production/emission requires one mesh");
            if(k.transpose || (k.time_derivative&&role!="storage"))
                throw std::runtime_error("Precursor physical role does not support transpose or an extra time derivative");
            auto native=k;native.type="mass";native.parameters.clear();
            double scale=1.;
            if(role=="birth") {
                const double beta=contributionReal(k,"beta");
                if(beta<0||beta>1)throw std::runtime_error("Delayed fraction must be in [0,1]");
                const auto& values=std::get<std::vector<double>>(k.parameters.at("values"));
                if(values.empty()&&k.coefficient.type.empty()&&k.coefficient_name.empty())
                    throw std::runtime_error("Precursor birth requires explicit nu-fission cross section");
                for(double value:values)if(value<0)throw std::runtime_error("Nu-fission cross section must be nonnegative");
                if(!k.coefficient.type.empty()&&k.coefficient.value<0)throw std::runtime_error("Nu-fission cross section must be nonnegative");
                scale=-beta;native.parameters["values"]=values;
            } else {
                if(!k.coefficient_name.empty()||(!k.coefficient.type.empty()&&k.coefficient.value!=1.))throw std::runtime_error("Precursor storage/decay/emission coefficient is defined by its physical parameters");
                native.coefficient.type="constant";
                native.coefficient.value=role=="storage"?1.:contributionReal(k,"lambda");
                if(native.coefficient.value<=0)throw std::runtime_error("Decay constant must be positive");
                if(role=="emission") {
                    const double spectrum=contributionReal(k,"spectrum");
                    if(spectrum<0||spectrum>1)throw std::runtime_error("Delayed spectrum must be in [0,1]");
                    scale=-spectrum;
                }
            }
            auto piece=c.components.declareContribution(native,c);
            for(auto& term:piece.contributions) {term.scale*=scale;term.time_derivative=role=="storage";}
            piece.data_identities["physics"]=parameterIdentity(k.parameters);
            return piece;
        },schema);
    }
}
}
