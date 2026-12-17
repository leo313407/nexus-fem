#include "nexus/registry/component_registry.hpp"
#include "nexus/discretization/rt_l2_divergence.hpp"
namespace Nexus {
namespace {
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
          .required("coefficient", ComponentParameterKind::CoefficientInput)
          .optional("scale", ComponentParameterKind::Scalar, 1.0)
          .optional("transpose", ComponentParameterKind::Boolean, false);
    return schema;
}
} // namespace

void registerPlatformBlockOperators(ComponentRegistry& registry) {
    registry.registerBlockBilinearOperator(
        "vector_mass", "RT", [](mfem::BilinearForm& form, mfem::Coefficient& coefficient) {
            form.AddDomainIntegrator(new mfem::VectorFEMassIntegrator(coefficient));
        }, true, bilinearSchema());
    registry.registerMixedOperator(
        "divergence", "RT", "L2", [](mfem::MixedBilinearForm& form) {
            form.AddDomainIntegrator(new RtL2DivergenceIntegrator);
        }, mixedSchema());
    registry.registerBlockLinearOperator("vector_source", "RT", linearSchema());
    registry.registerBlockLinearOperator("scalar_source", "L2", linearSchema());
}
}
