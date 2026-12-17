#include "nexus/config/case_config.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/navier_stokes/navier_transient_system.hpp"
#include "nexus/navier_stokes/stokes_linear_system.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"

namespace Nexus {
namespace {
ComponentParameterSchema navierSchema()
{
    ComponentParameterSchema schema;
    schema.optional("exact_solution", ComponentParameterKind::String, std::string{})
          .optional("viscosity", ComponentParameterKind::Scalar, 1.0)
          .optional("partial_assembly", ComponentParameterKind::Boolean, true)
          .optional("numerical_integration", ComponentParameterKind::Boolean, false)
          .optional("max_cfl", ComponentParameterKind::Scalar, 1.0e30)
          .optional("heat_source_system", ComponentParameterKind::String, std::string{})
          .optional("coupling_strength", ComponentParameterKind::Scalar, 1.0)
          .optional("buoyancy_reference_temperature", ComponentParameterKind::Scalar, 0.0);
    return schema;
}
ComponentParameterSchema bilinearSchema()
{
    ComponentParameterSchema schema;
    schema.required("trial_field", ComponentParameterKind::FieldReference)
          .required("test_field", ComponentParameterKind::FieldReference)
          .required("coefficient", ComponentParameterKind::CoefficientInput)
          .optional("scale", ComponentParameterKind::Scalar, 1.0)
          .optional("transpose", ComponentParameterKind::Boolean, false);
    return schema;
}
ComponentParameterSchema mixedSchema()
{
    ComponentParameterSchema schema;
    schema.required("trial_field", ComponentParameterKind::FieldReference)
          .required("test_field", ComponentParameterKind::FieldReference)
          .optional("scale", ComponentParameterKind::Scalar, 1.0)
          .optional("transpose", ComponentParameterKind::Boolean, false);
    return schema;
}
ComponentParameterSchema linearSchema()
{
    ComponentParameterSchema schema;
    schema.required("test_field", ComponentParameterKind::FieldReference)
          .optional("scale", ComponentParameterKind::Scalar, 1.0)
          .optional("transpose", ComponentParameterKind::Boolean, false);
    return schema;
}
} // namespace

void registerNavierStokesModule(ComponentRegistry& registry)
{
    registry.registerModule("navier");
    registry.registerModule("stokes");
    registry.registerSystem("navier", [](const SystemConfig& config, FieldRegistry& fields,
                                          RuntimeContext& runtime, ComponentRegistry&,
                                          CouplingGraph& coupling, CoefficientRegistry&) {
        for(const auto& [name,value]:config.execution)if(name!="bdf_order")
            throw std::runtime_error("Navier does not consume execution control: "+name);
        return std::make_unique<NavierTransientSystem>(config, fields, runtime, coupling);
    }, navierSchema());
    registry.registerBoundary("velocity_dirichlet");
    registry.registerBoundary("free_slip");
    registry.registerSystem("stokes", [](const SystemConfig& config, FieldRegistry& fields,
                                          RuntimeContext& runtime, ComponentRegistry& components,
                                          CouplingGraph&, CoefficientRegistry&) {
        if(!config.execution.empty())throw std::runtime_error("Stokes does not consume equation execution controls");
        return std::make_unique<StokesLinearSystem>(config, fields, runtime, components);
    }, ComponentParameterSchema{}.optional("viscosity", ComponentParameterKind::Scalar, 1.0));
    registry.registerBlockBilinearOperator(
        "vector_diffusion", "H1", [](mfem::BilinearForm& form, mfem::Coefficient& coefficient) {
            form.AddDomainIntegrator(new mfem::VectorDiffusionIntegrator(coefficient));
        }, true, bilinearSchema());
    registry.registerMixedOperator(
        "h1_divergence", "H1", "H1", [](mfem::MixedBilinearForm& form) {
            form.AddDomainIntegrator(new mfem::VectorDivergenceIntegrator);
        }, mixedSchema());
    registry.registerBlockLinearOperator("h1_vector_source", "H1", linearSchema());
    registry.registerBlockLinearOperator("h1_scalar_source", "H1", linearSchema());
}

} // namespace Nexus
