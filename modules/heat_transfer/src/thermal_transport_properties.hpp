#pragma once
#include "nexus/coefficient/bound_vector_coefficient.hpp"
#include "nexus/coefficient/coefficient_registry.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/coupling/quadrature_coefficient.hpp"
#include "nexus/discretization/stabilization.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/field/field_resources.hpp"
#include "nexus/heat_transfer/thermal_physics.hpp"
#include "nexus/material/accepted_material_set.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
namespace Nexus {
// Shared physical observations and coefficient lifetimes, never a complete equation.
// Resources are acquired by the selected term before the lifecycle is initialized.
class ThermalTransportProperties final {
  public:
    ThermalTransportProperties(SystemConfig, FieldRegistry &, RuntimeContext &, ComponentRegistry &,
                          CouplingGraph &, CoefficientRegistry &);
    mfem::Coefficient &capacityCoefficient();
    mfem::Coefficient &diffusionCoefficient();
    mfem::Coefficient &sourceCoefficient();
    BoundVectorCoefficient &velocity();
    std::vector<Observation> observations();
    std::vector<Contribution> terms(const std::string &role);
    void declareDiagnostics(EquationPiece &);
    SystemConfig config;
    RuntimeContext &runtime;
    ComponentRegistry &components;
    CouplingGraph &coupling;
    CoefficientRegistry &coefficients;
    Field &temperature;
    ThermalParameters parameters;
    std::string assembly;
    std::shared_ptr<AcceptedMaterialSet> accepted;
    std::shared_ptr<FieldResources> resources;
    std::shared_ptr<ScalarCoefficient> explicit_source;
    std::shared_ptr<QuadratureDataCoefficient> coupled_source;

  private:
    ScalarCoefficient &scalarCoefficient(const std::string &, double);
    bool material_mode = false;
    MaterialRuntime *material = nullptr;
    std::unique_ptr<BoundVectorCoefficient> velocity_;
    std::shared_ptr<MaterialPropertyCoefficient> density, heat_capacity, conductivity,
        source_property;
    std::unique_ptr<mfem::ProductCoefficient> capacity_product;
    mfem::Coefficient *capacity_ = nullptr, *diffusion_ = nullptr, *source_ = nullptr;
    std::unique_ptr<StreamlineTestVelocity> supg_velocity;
    std::unique_ptr<mfem::MatrixCoefficient> streamline_tensor;
    std::unique_ptr<mfem::VectorCoefficient> supg_source;
    bool source_is_quadrature = false;
};
} // namespace Nexus
