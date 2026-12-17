#include "twigl_equation.hpp"
#include "nexus/config/system_settings.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <array>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace Nexus {
namespace {
std::shared_ptr<mfem::PWConstCoefficient> regional(std::array<double,3> values) {
    auto coefficient=std::make_shared<mfem::PWConstCoefficient>(3);
    for(int i=0;i<3;++i)(*coefficient)(i+1)=values[i];return coefficient;
}
class PerturbedAbsorption final:public mfem::PWConstCoefficient {
public:
    explicit PerturbedAbsorption(std::string perturbation):mfem::PWConstCoefficient(3),perturbation_(std::move(perturbation)) {SetTime(0.0);}
    void SetTime(double time)override {
        mfem::Coefficient::SetTime(time);double factor=1.0;
        if(perturbation_=="step" && time>0.0)factor=0.97666;
        else if(perturbation_=="ramp")factor=time<=0.2?1.0-0.11667*time:0.97666;
        if(factor!=factor_) {
            mfem::Vector values(3);auto* data=values.HostWrite();data[0]=0.15*factor;data[1]=0.15;data[2]=0.05;
            UpdateConstants(values);factor_=factor;++revision_;
        }
    }
    std::uint64_t revision()const{return revision_;}
private:std::string perturbation_;double factor_=-1.0;std::uint64_t revision_=0;
};
Contribution term(std::string name,NumericalTerm kind,std::string test,std::string trial,
                  std::shared_ptr<mfem::Coefficient> coefficient,double scale=1.0) {
    Contribution result;result.name=std::move(name);result.kind=kind;result.test_field=std::move(test);
    result.trial_field=std::move(trial);result.coefficient=std::move(coefficient);result.scale=scale;return result;
}
}

EquationDefinition declareTwigl(const SystemConfig& config,FieldRegistry& fields,RuntimeContext& runtime) {
    const bool transient=config.type=="twigl_kinetics";
    if(config.equation.fields.size()!=(transient?3:2) || !config.equation.kernels.empty())
        throw std::runtime_error("TWIGL needs two flux fields and, for kinetics, one precursor field; kernels must be empty");
    const auto fast=config.equation.fields[0],thermal=config.equation.fields[1];
    const auto precursor=transient?config.equation.fields[2]:std::string{};
    for(const auto& name:{fast,thermal})if(fields.get(name).descriptor().family!="H1")throw std::runtime_error("TWIGL flux uses scalar H1 fields");
    if(transient && fields.get(precursor).descriptor().family!="L2")throw std::runtime_error("TWIGL local precursor density uses L2");
    auto& mesh=*fields.get(fast).space().GetMesh();
    if(mesh.attributes.Max()!=3)throw std::runtime_error("TWIGL requires reference material attributes 1, 2, 3");
    const auto perturbation=systemString(config,"perturbation","step");
    if(perturbation!="step"&&perturbation!="ramp"&&perturbation!="none")throw std::runtime_error("TWIGL perturbation must be step, ramp, or none");
    constexpr double beta=0.0075,lambda=0.08;
    auto d1=regional({1.4,1.4,1.3}),d2=regional({0.4,0.4,0.5});
    auto removal=regional({0.02,0.02,0.018}),absorption=regional({0.15,0.15,0.05});
    auto f1=regional({0.007,0.007,0.003}),f2=regional({0.2,0.2,0.06});
    auto scatter=std::make_shared<mfem::ConstantCoefficient>(0.01);
    auto eigen=std::make_shared<EigenProblemDefinition>();
    eigen->left.fields=eigen->right.fields={fast,thermal};
    eigen->left.contributions={term("diffusion_fast",NumericalTerm::Diffusion,fast,fast,d1),
        term("removal_fast",NumericalTerm::Mass,fast,fast,removal),
        term("diffusion_thermal",NumericalTerm::Diffusion,thermal,thermal,d2),
        term("absorption_thermal",NumericalTerm::Mass,thermal,thermal,absorption),
        term("downscatter",NumericalTerm::Mass,thermal,fast,scatter,-1.0)};
    eigen->right.contributions={term("fission_fast",NumericalTerm::Mass,fast,fast,f1),term("fission_thermal",NumericalTerm::Mass,fast,thermal,f2)};
    for(const auto& field:{fast,thermal}){EssentialCondition boundary;boundary.field=field;boundary.attributes={2,3};eigen->left.essential.push_back(boundary);}
    eigen->normalization={term("power_fast",NumericalTerm::Source,fast,"",f1),term("power_thermal",NumericalTerm::Source,thermal,"",f2)};
    eigen->options.max_iterations=1000;eigen->options.eigenvalue_tolerance=1e-11;eigen->options.residual_tolerance=1e-10;
    EquationDefinition equation=eigen->left;
    equation.integral_observables["fission_power"]=eigen->normalization;
    equation.integral_observables["fast_flux_integral"]={term("fast_integral",NumericalTerm::Source,fast,"",std::make_shared<mfem::ConstantCoefficient>(1.0))};
    equation.integral_observables["thermal_flux_integral"]={term("thermal_integral",NumericalTerm::Source,thermal,"",std::make_shared<mfem::ConstantCoefficient>(1.0))};
    if(!transient){equation.eigenproblem=eigen;return equation;}
    equation.fields.push_back(precursor);equation.checkpoint_prefix="kinetics";
    auto perturbed=std::make_shared<PerturbedAbsorption>(perturbation);
    equation.contributions[3].coefficient=perturbed;
    equation.contributions[3].time_dependent=true;
    equation.contributions[3].revision=[perturbed]{return perturbed->revision();};
    equation.diagnostics=[perturbed](const FieldRegistry&){return std::map<std::string,double>{{"thermal_absorption_region_1",(*perturbed)(1)}, {"cross_section_time",perturbed->GetTime()}};};
    auto storage1=term("storage_fast",NumericalTerm::Mass,fast,fast,std::make_shared<mfem::ConstantCoefficient>(1e-7));storage1.time_derivative=true;
    auto storage2=term("storage_thermal",NumericalTerm::Mass,thermal,thermal,std::make_shared<mfem::ConstantCoefficient>(5e-6));storage2.time_derivative=true;
    auto storageC=term("storage_precursor",NumericalTerm::Mass,precursor,precursor,std::make_shared<mfem::ConstantCoefficient>(1.0));storageC.time_derivative=true;
    equation.contributions.insert(equation.contributions.end(),{storage1,storage2,storageC,
        term("prompt_fast",NumericalTerm::Mass,fast,fast,f1,-(1-beta)),
        term("prompt_thermal",NumericalTerm::Mass,fast,thermal,f2,-(1-beta)),
        term("delayed_emission",NumericalTerm::Mass,fast,precursor,std::make_shared<mfem::ConstantCoefficient>(lambda),-1.0),
        term("decay",NumericalTerm::Mass,precursor,precursor,std::make_shared<mfem::ConstantCoefficient>(lambda)),
        term("birth_fast",NumericalTerm::Mass,precursor,fast,f1,-beta),
        term("birth_thermal",NumericalTerm::Mass,precursor,thermal,f2,-beta)});
    auto initialization=std::make_shared<InitialStateDefinition>();initialization->eigenproblem=eigen;
    initialization->scale_by_eigenvalue={"prompt_fast","prompt_thermal","birth_fast","birth_thermal"};
    initialization->equilibrium=std::make_shared<EquationDefinition>();initialization->equilibrium->fields={precursor};
    initialization->equilibrium->contributions={term("decay",NumericalTerm::Mass,precursor,precursor,std::make_shared<mfem::ConstantCoefficient>(lambda)),
        term("birth_fast",NumericalTerm::Mass,precursor,fast,f1,-beta),term("birth_thermal",NumericalTerm::Mass,precursor,thermal,f2,-beta)};
    initialization->equilibrium_scale_by_eigenvalue={"birth_fast","birth_thermal"};equation.initial_state=initialization;
    equation.integral_observables["precursor_integral"]={term("precursor_integral",NumericalTerm::Source,precursor,"",std::make_shared<mfem::ConstantCoefficient>(1.0))};
    auto trace=std::make_shared<std::vector<std::array<double,5>>>();
    equation.checkpoint_state=[trace]{auto saved=*trace;return stateSnapshot([trace,saved]{*trace=saved;});};
    equation.observe_values=[trace](double time,const std::map<std::string,double>& values){
        const std::array<double,5> row{time,values.at("fission_power"),values.at("fast_flux_integral"),values.at("thermal_flux_integral"),values.at("precursor_integral")};
        if(!trace->empty()&&std::abs(trace->back()[0]-time)<1e-13)trace->back()=row;else trace->push_back(row);
    };
    const bool root=runtime.isRoot();const auto name=config.name;
    equation.write_diagnostics=[trace,root,name](const std::filesystem::path& directory){if(!root)return;
        std::ofstream out(directory/(name+"-history.csv"));out<<"time,power,fast_integral,thermal_integral,precursor_integral\n"<<std::setprecision(17);
        for(const auto& row:*trace)out<<row[0]<<','<<row[1]<<','<<row[2]<<','<<row[3]<<','<<row[4]<<'\n';
        if(!out)throw std::runtime_error("Cannot write kinetics history");};
    return equation;
}
} // namespace Nexus
