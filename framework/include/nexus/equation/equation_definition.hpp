#pragma once

#include "mfem.hpp"
#include "nexus/state/state_transaction.hpp"
#include "nexus/equation/dependency.hpp"
#include "nexus/equation/local_response.hpp"
#include "nexus/material/scalar_material_response.hpp"
#include "nexus/config/case_config.hpp"
#include "nexus/solver/eigen_solver.hpp"
#include <algorithm>
#include <array>
#include <functional>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include <type_traits>

namespace Nexus {

class FieldRegistry;
class RuntimeContext;
class EquationLifecycle;

enum class NumericalTerm { Diffusion, Mass, VectorMass, Divergence, BoundaryMass, Source, VectorSource,
                           BoundarySource, NormalBoundarySource, GradientSource, Convection, TestConvection, TensorDiffusion };

// Standard mathematical templates. Backend objects are an optional coefficient
// bridge for existing providers, never forms, solvers or assembly callbacks.
struct Contribution {
    std::string name;
    std::string diagnostic_group;
    std::string test_field;
    std::string trial_field;
    StateLevel trial_state = StateLevel::Current;
    NumericalTerm kind = NumericalTerm::Mass;
    double scale = 1.0;
    bool transpose = false;
    bool time_derivative = false;
    bool preconditioning = true;
    bool time_dependent = false;
    bool refresh_on_snapshot = false;
    std::function<std::uint64_t()> revision;
    std::vector<int> attributes;
    std::shared_ptr<mfem::Coefficient> coefficient;
    std::shared_ptr<mfem::VectorCoefficient> vector_coefficient;
    std::shared_ptr<mfem::MatrixCoefficient> matrix_coefficient;
    // Optional exact attribute table. Besides evaluation this supplies a
    // numerical identity for safe reuse across equivalent field spaces.
    std::vector<double> attribute_values;
};

struct StructuredMassContribution {
    std::string name;
    std::vector<std::string> fields;
    int regions = 1;
    std::vector<int> attribute_region;
    std::vector<double> coupling; // [region][target][source]
    std::vector<double> left, right; // optional exact rank-one factors per region
    double scale = 1.0;
    bool fp32 = false;
};

// Test channels define the weak pairing. A scalar flux response, for example,
// pairs with the test Gradient channels; a vector source pairs with Value.
struct TestChannel {
    EvaluationChannel channel = EvaluationChannel::Value;
    int component = 0;
};
struct LocalContribution {
    std::string name, test_field;
    // Exterior trace of the adjacent volume FE; attributes select boundary
    // labels, while material responses retain the adjacent domain attribute.
    bool boundary = false;
    // BDF1 of the complete local scalar storage response, with its own true
    // accepted quadrature history; its input may belong to another field row.
    bool time_derivative = false;
    // Used only in accepted_metrics: reduce the weak pairing against one,
    // optionally publishing its scalar cell-average L2 projection.
    bool integral = false;
    std::string output_field;
    std::vector<FieldRead> reads;
    std::vector<TestChannel> tests;
    std::shared_ptr<const LocalResponse> response;
    std::vector<int> attributes;
    int integration_order = -1;
    std::string integration_rule = "gauss";
    // True means affine in ALL current reads, including coefficient/product
    // dependencies. The compiler can then use its exact action directly.
    bool affine = false;
    // Optional complete dependency structure: (i,j) is nonlinear only when
    // BOTH reads are current unknowns in this group. This distinguishes a
    // bilinear coupled term from its affine, frozen-coefficient subproblem.
    std::vector<std::pair<int,int>> nonlinear_pairs;
    // Value/flux material admissibility is checked collectively before a
    // trial is used. NaN outputs also reject the trial.
    std::function<bool(const mfem::Vector&)> admissible;
    std::vector<MaterialUse> materials; // outputs appended after the explicit physics reads

};

// SUPG of the complete declared scalar volume residual. Direction is a
// prescribed unit vector; tau = strength * element length in that direction.
struct StreamlineStabilization {
    std::string field;
    std::vector<double> direction;
    double strength = 0.5;
};
struct EssentialCondition {
    std::string field;
    std::vector<int> attributes;
    double value = 0.0;
    std::shared_ptr<mfem::Coefficient> coefficient;
    bool normal = false;
    std::function<double(const mfem::Vector&)> scalar_value;
    std::function<void(const mfem::Vector&, mfem::Vector&)> vector_value;
};

struct EigenProblemDefinition;
struct InitialStateDefinition;
struct ResidualBalance {
    std::string field;
    double absolute_reference = 1.;
};
struct EquationDefinition {
    std::map<std::string,std::string> formula_revisions;
    std::map<std::string,std::string> data_identities; // Actual external/static physical data, scoped to this declaration.
    // Local is available for explicit discrete formulations/reference miniapps;
    // conforming true DOFs remain the normal platform contract.
    std::shared_ptr<EquationLifecycle> lifecycle;
    bool defer_compilation = false; // declared external data become valid at the first solve snapshot
    bool local_algebra = false;
    bool repeated_diagonal = false;
    bool reuse_preconditioner = true;
    int default_time_order = 2;
    std::function<void(double)> prepare_coefficients;

    std::vector<std::string> fields;
    std::vector<Contribution> contributions;
    std::vector<LocalContribution> local_contributions;
    std::vector<StreamlineStabilization> stabilizations;
    std::vector<StructuredMassContribution> structured_contributions;
    std::vector<EssentialCondition> essential;
    std::vector<std::string> zero_mean_fields;
    struct SaddleBlock { std::string primary_field, multiplier_field; };
    std::vector<SaddleBlock> saddle_blocks;
    std::map<std::string, LocalContribution> accepted_metrics;
    std::map<std::string, ResidualBalance> residual_balances;
    std::map<std::string, std::vector<Contribution>> integral_observables;
    std::function<std::map<std::string, double>(const FieldRegistry&)> diagnostics;
    std::map<std::string,double> constant_metrics;
    std::shared_ptr<EigenProblemDefinition> eigenproblem;
    std::shared_ptr<InitialStateDefinition> initial_state;
    std::function<void(double,const FieldRegistry&)> observe_accepted;
    std::function<void(double,const std::map<std::string,double>&)> observe_values;
    std::function<void(const std::filesystem::path&)> write_diagnostics;
    std::vector<DependencyDescriptor> dependency_descriptors; // appended coefficient/material reads
    std::vector<FieldQuantityContract> quantities;
    // Optional owner snapshot for mutable observer/physical data outside lifecycle.
    std::function<std::unique_ptr<StateSnapshot>()> checkpoint_state;
    std::string preferred_workflow; // selection default, distinct from available operators
};

// Generic algebraic initialization/workflow, also used by reaction-diffusion
// eigenproblems. Neither this contract nor its implementation knows neutronics.
struct EigenProblemDefinition {
    EquationDefinition left, right;
    // Optional relationship of the ordinary equation operator to A and B.
    // Used only by operator audits; {0,0} leaves that relationship unspecified.
    std::array<double,2> audit_combination{0.0,0.0};
    std::vector<Contribution> normalization;
    double normalization_value = 1.0;
    EigenSolverOptions options;
    std::shared_ptr<void> normalization_owner;
    std::vector<std::string> configured_options;
};
struct InitialStateDefinition {
    std::shared_ptr<EigenProblemDefinition> eigenproblem;
    std::vector<std::string> scale_by_eigenvalue;
    std::shared_ptr<EquationDefinition> equilibrium;
    std::vector<std::string> equilibrium_scale_by_eigenvalue;
};

std::vector<DependencyDescriptor> describeDependencies(const EquationDefinition&, const std::string& system);
} // namespace Nexus
