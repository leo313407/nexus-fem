#pragma once
#include "nexus/coefficient/coefficient_registry.hpp"
#include "nexus/coupling/quadrature_coefficient.hpp"
#include "nexus/equation/equation_lifecycle.hpp"
#include "nexus/material/accepted_material_set.hpp"
namespace Nexus {
struct EquationPiece;
class FieldResources final : public EquationLifecycle,
                             public std::enable_shared_from_this<FieldResources> {
  public:
    FieldResources(SystemConfig, Field &, FieldRegistry &, RuntimeContext &, ComponentRegistry &,
                   CouplingGraph &, CoefficientRegistry &);
    bool requiresStepData() const override { return false; }
    bool memberScoped() const override { return true; }
    std::shared_ptr<AcceptedMaterialSet> materials() const { return materials_; }
    ScalarCoefficient &scalar(const std::string &name, double fallback);
    std::shared_ptr<ScalarCoefficient> expression(const std::string &);
    std::shared_ptr<QuadratureDataCoefficient> transferred(const std::string &source,
                                                           const std::string &quantity);
    void refresh(double);
    void attach(EquationPiece &);
    // Names are supplied by the physical/application declaration. The service
    // observes only acquired properties and owns output traversal.
    void attachDiagnostics(EquationPiece &, std::map<PropertyKey, std::string> aliases,
                           StateKey state, std::string prepared_alias,
                           std::map<PropertyKey, std::string> output_files = {});
    std::unique_ptr<StateSnapshot> checkpointState() override;
    void setup(const TimeState &) override;
    bool prepare(const TimeState &) override;
    void commit(const TimeState &) override;
    void rollback(const TimeState &) override;
    void save(const std::filesystem::path &) const override;
    void load(const std::filesystem::path &, const TimeState &) override;
    std::map<std::string, std::string> checkpointIdentity() const override;
    std::map<std::string, std::string> checkpointMetadata() const override;
    std::uint64_t preparedRevision(const StateKey &) const;
    std::uint64_t rebuilds() const { return rebuilds_; }

  private:
    SystemConfig config_;
    Field &field_;
    RuntimeContext &runtime_;
    ComponentRegistry &registry_;
    CouplingGraph &coupling_;
    CoefficientRegistry &coefficients_;
    std::shared_ptr<AcceptedMaterialSet> materials_;
    std::vector<std::shared_ptr<ScalarCoefficient>> scalars_;
    std::vector<std::shared_ptr<QuadratureDataCoefficient>> transfers_;
    std::map<StateKey, std::uint64_t> prepared_;
    std::uint64_t rebuilds_ = 0;
};
} // namespace Nexus
