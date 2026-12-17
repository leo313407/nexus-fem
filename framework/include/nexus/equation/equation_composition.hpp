#pragma once
#include "nexus/diagnostics/observation.hpp"
#include "nexus/equation/equation_definition.hpp"
#include "nexus/registry/component_parameter_schema.hpp"
#include <any>
#include <functional>

namespace Nexus {
class ComponentRegistry;
class CoefficientRegistry;
class CouplingGraph;

// A physical item may expand into a family of contributions, but cannot choose
// an equation workflow, unknown ownership, an eigenproblem or an initialization.
struct EquationPiece {
    std::map<std::string, std::string> formula_revisions;
    std::map<std::string, std::string>
        data_identities; // Actual external/static physical data, scoped to this declaration.
    std::vector<Contribution> contributions;
    std::vector<LocalContribution> local_contributions;
    std::vector<StreamlineStabilization> stabilizations;
    std::vector<StructuredMassContribution> structured_contributions;
    std::vector<EssentialCondition> essential;
    std::vector<FieldQuantityContract> quantities;
    std::vector<DependencyDescriptor> dependencies;
    std::map<std::string, LocalContribution> accepted_metrics;
    std::map<std::string, ResidualBalance> residual_balances;
    std::map<std::string, std::vector<Contribution>> integral_observables;
    std::map<std::string, double> constant_metrics;
    std::shared_ptr<EquationLifecycle> lifecycle;
    bool lifecycle_equation_view = false; // shared physical owner consumes sibling numerical roles
    // Shared owners are identified independently of the number of items using them.
    std::shared_ptr<void> owner;
    std::function<void(double)> prepare;
    std::function<std::unique_ptr<StateSnapshot>()> checkpoint;
    std::function<std::map<std::string, double>(const FieldRegistry &)> diagnostics;
    std::function<void(double, const std::map<std::string, double> &)> observe;
    std::function<void(const std::filesystem::path &)> write;
    bool defer_compilation = false;
    std::vector<Observation> observations;
};

struct ContributionPort {
    QuantityContract quantity;
    std::string role = "input";
    bool required = true;
    bool allow_value = false;
    bool allow_transfer = false; // explicit frozen connection, never a Current derivative
};
struct ContributionDescriptor {
    ComponentParameterSchema parameters;
    std::vector<ContributionPort> ports;
    std::string description;
    std::string resource_group; // shared physical parameters; never selects a numerical backend
};
struct ContributionContext {
    const SystemConfig &system;
    FieldRegistry &fields;
    RuntimeContext &runtime;
    ComponentRegistry &components;
    CouplingGraph &coupling;
    CoefficientRegistry &coefficients;
    std::shared_ptr<std::map<std::string, std::any>> owners =
        std::make_shared<std::map<std::string, std::any>>();
    std::string role = "ordinary";
    const EquationConfig *equation = nullptr;
    const KernelConfig *declaration =
        nullptr; // supplied parameters, valid only during the declaration callback
    template <class T, class Factory>
    std::shared_ptr<T> sharedOwner(const std::string &identity, Factory create) const {
        auto found = owners->find(identity);
        if (found == owners->end())
            found = owners->emplace(identity, std::shared_ptr<T>(create())).first;
        try {
            return std::any_cast<std::shared_ptr<T>>(found->second);
        } catch (const std::bad_any_cast &) {
            throw std::runtime_error("Contribution owner identity has conflicting types: " +
                                     identity);
        }
    }
};
using ContributionBuilder =
    std::function<EquationPiece(const KernelConfig &, const ContributionContext &)>;

EquationDefinition composeEquation(const SystemConfig &, FieldRegistry &, RuntimeContext &,
                                   ComponentRegistry &, CouplingGraph &, CoefficientRegistry &);

void registerPlatformContributions(ComponentRegistry &);
void registerPlatformObservations(ComponentRegistry &);
std::shared_ptr<mfem::Coefficient> contributionCoefficient(const KernelConfig &,
                                                           const ContributionContext &,
                                                           const std::string &field);
SystemConfig sharedContributionConfig(const KernelConfig &, const ContributionContext &,
                                      const std::string &field);
bool hasTimeStorage(const EquationDefinition &);
std::string bindingIdentity(const std::map<std::string, MaterialStateConfig> &);
std::string parameterIdentity(const ComponentParameters &);
// Common item parameter access; parameters are resolved by the registered schema.
double contributionReal(const KernelConfig &, const std::string &);
std::string contributionString(const KernelConfig &, const std::string &);
FieldRead contributionRead(const KernelConfig &, const std::string &,
                           EvaluationChannel = EvaluationChannel::Value, int = 0);
} // namespace Nexus
