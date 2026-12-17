#pragma once
#include "nexus/equation/equation_definition.hpp"
#include "nexus/linear_algebra/block_layout.hpp"
#include "nexus/solver/solve_group.hpp"
#include "nexus/time/step_data.hpp"
#include <map>
#include <memory>

namespace Nexus {
class Field;
class DiscretePlanCache;

// A persistent compilation of weak contributions. All physical equations use
// this same residual/action/constraint contract; template selection is local to
// each contribution and independent of the registry's physics type names.
class DiscretePlan final : public GroupLinearization {
public:
    class Impl; // public type name required by CUDA extended-lambda instantiation
    DiscretePlan(EquationDefinition, FieldRegistry&, RuntimeContext&, std::string assembly,
                 std::shared_ptr<DiscretePlanCache> cache = {}, std::string identity = "standalone");
    ~DiscretePlan();
    std::unique_ptr<StateSnapshot> checkpointState();
    const std::string& identity() const;
    const BlockLayout& layout() const;
    std::vector<Field*> fields() const;
    const mfem::Array<int>& essential() const;
    const mfem::Vector& prescribed() const;
    std::vector<EquationDependency> dependencies() const;
    void gather(mfem::Vector&) const;
    void publish(const mfem::Vector&);
    void snapshotExternal();
    void recompile();
    const EvaluationVersions& versions() const;
    void restoreAcceptedVersion(std::uint64_t);
    void setTime(double time);
    void setTimeDerivative(double scale, const mfem::Vector& history);
    void accept(const mfem::Vector&, bool notify = true);
    bool hasLocalStorage() const;
    bool localStorageReady() const;
    void commitLocalStorage();
    void beginLocalStorageStep();
    void saveLocalStorage(const std::filesystem::path&) const;
    void loadLocalStorage(const std::filesystem::path&);
    // Complete published-field residual with all accumulation terms disabled.
    bool steadyResidual(mfem::Vector&);
    void writeDiagnostics(const std::filesystem::path&) const;
    const std::map<std::string,double>& acceptedMetrics() const;
    const std::string& preconditionerName() const;
    std::shared_ptr<DiscretePlanCache> cache() const;
    bool requiresOuterIteration() const;
    mfem::Operator& affineOperator();
    void affineRhs(mfem::Vector&);
    TransientStepData stepData(const mfem::Vector& old_state, const mfem::Vector& state, double dt) const;
    double compilationSeconds() const;
    void setDiagnosticProbes(bool);
    void setSolverOptions(const SolverConfig&);
    void setNonlinearPreconditionerReuseSolves(int count);
    bool residual(const mfem::Vector&, EvaluationPoint, mfem::Vector&) override;
    void analyticAction(const mfem::Vector&, mfem::Vector&) const override;
    const mfem::Operator& assembledTangent() override;
    void auditLinearization(const mfem::Vector&, mfem::Solver*) override;
    mfem::Solver* refreshPreconditioner(const mfem::Array<int>&) override;
    mfem::Solver* acquirePreconditioner(const mfem::Array<int>&, bool allow_reuse, bool& rebuilt) override;
    std::map<std::string,double> diagnostics() const;
private:
    std::unique_ptr<Impl> impl_;
};

std::unique_ptr<LinearSystem> buildEquationSystem(const SystemConfig&, EquationDefinition,
    FieldRegistry&, RuntimeContext&, bool transient = false);
std::unique_ptr<LinearSystem> buildEquationGroup(const SolveConfig::Group&,
    const std::vector<const SystemConfig*>&, std::vector<EquationDefinition>,
    FieldRegistry&, RuntimeContext&, bool transient = false);
} // namespace Nexus
