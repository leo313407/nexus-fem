#include "nexus/coefficient/native_scalar_traits.hpp"
#include "thermal_transport_properties.hpp"
namespace Nexus {
std::vector<Contribution> ThermalTransportProperties::terms(const std::string& role) {
    std::vector<Contribution> result;
    auto alias=[](auto& value){return std::shared_ptr<mfem::Coefficient>(&value,[](auto*){});};
    auto add=[&](std::string name,NumericalTerm kind,mfem::Coefficient* scalar=nullptr)->Contribution& {
        Contribution c;c.name=name;c.diagnostic_group=name;c.test_field=temperature.descriptor().name;c.kind=kind;
        if(kind!=NumericalTerm::Source&&kind!=NumericalTerm::GradientSource)c.trial_field=c.test_field;
        if(scalar)c.coefficient=alias(*scalar);c.refresh_on_snapshot=true;
        if(scalar&&nativeConstant(scalar))c.refresh_on_snapshot=false;
        result.push_back(std::move(c));return result.back();
    };
    if(role=="storage") {
        auto& c=add("accumulation",NumericalTerm::Mass,&capacityCoefficient());c.time_derivative=true;
        if(material_mode)c.revision=[this]{return density->dataRevision()+heat_capacity->dataRevision();};
    } else if(role=="diffusion") {
        auto& c=add("diffusion",NumericalTerm::Diffusion,&diffusionCoefficient());
        if(material_mode)c.revision=[this]{return conductivity->dataRevision();};
    } else if(role=="source") {
        auto& c=add("source",NumericalTerm::Source,&sourceCoefficient());c.scale=parameters.coupling_strength;
        if(source_property)c.revision=[this]{return source_property->dataRevision();};
    } else if(role=="advection") {
        if(auto* v=velocity().coefficient()) {
            auto& c=add("advection",NumericalTerm::Convection);c.preconditioning=false;
            c.vector_coefficient=std::shared_ptr<mfem::VectorCoefficient>(v,[](auto*){});
        }
    } else if(role=="stabilization") {
        if(parameters.stabilization=="none")return result;
        if(parameters.stabilization!="supg")throw std::runtime_error("Transient thermal stabilization must be none or supg");
        if(material_mode)throw std::runtime_error("Material thermal mode does not support advection or SUPG");
        auto* v=velocity().coefficient();
        if(!v||parameters.supg_scale<=0)throw std::runtime_error("Transient thermal SUPG requires an advection velocity and positive scale");
        if(!supg_velocity)supg_velocity=std::make_unique<StreamlineTestVelocity>(*v,*temperature.space().GetMesh(),parameters.diffusivity,parameters.supg_scale);
        if(!streamline_tensor)streamline_tensor=std::make_unique<HostOuterProductCoefficient>(*supg_velocity,*v);
        auto& time=add("stabilization_time",NumericalTerm::TestConvection);time.time_derivative=true;time.preconditioning=false;
        time.vector_coefficient=std::shared_ptr<mfem::VectorCoefficient>(supg_velocity.get(),[](auto*){});
        add("stabilization_streamline",NumericalTerm::TensorDiffusion).matrix_coefficient=std::shared_ptr<mfem::MatrixCoefficient>(streamline_tensor.get(),[](auto*){});
        if(!supg_source)supg_source=std::make_unique<HostScalarVectorProductCoefficient>(sourceCoefficient(),*supg_velocity);
        auto& load=add("stabilization_source",NumericalTerm::GradientSource);load.scale=parameters.coupling_strength;
        load.vector_coefficient=std::shared_ptr<mfem::VectorCoefficient>(supg_source.get(),[](auto*){});
    } else throw std::runtime_error("Unknown thermal transport role "+role);
    return result;
}
}
