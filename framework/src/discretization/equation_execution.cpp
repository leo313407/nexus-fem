#include "nexus/boundary/boundary_marker.hpp"
#include "nexus/compat/hypre_compat.hpp"
#include "nexus/config/system_settings.hpp"
#include "nexus/discretization/assembly_result.hpp"
#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/discretization/rt_l2_divergence.hpp"
#include "nexus/discretization/volume_quadrature.hpp"
#include "nexus/equation/equation_lifecycle.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/performance.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/solver/eigen_system.hpp"
#include "nexus/solver/pressure_solver_service.hpp"
#include "nexus/time/bdf.hpp"
#include "nexus/time/transient_system.hpp"
#include "nexus/time/vector_history.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace Nexus {
namespace {
bool planTelemetry(const std::string &key) {
    for (const auto *prefix : {"plan_", "compiled_", "operator_cache_", "state_",
                               "assembly_unique_", "assembly_material_"})
        if (key.rfind(prefix, 0) == 0)
            return true;
    return false;
}
mfem::Vector block(const mfem::Vector &v, const BlockLayout &layout, int i) {
    mfem::Vector result;
    const auto &offsets = layout.algebraOffsets();
    result.MakeRef(const_cast<mfem::Vector &>(v), offsets[i], offsets[i + 1] - offsets[i]);
    result.UseDevice(true);
    return result;
}
} // namespace

namespace {
class CompiledSystem : public LinearSystem {
  public:
    CompiledSystem(SystemConfig config, EquationDefinition definition, FieldRegistry &fields,
                   RuntimeContext &runtime)
        : config_(std::move(config)), runtime_(runtime),
          assembly_(config_.assembly == "auto" ? (runtime.usesDevice() ? "partial" : "full")
                                               : config_.assembly),
          plan_(definition, fields, runtime_, assembly_, {}, config_.name + "/ordinary"),
          solve_(plan_.layout(), runtime_), solver_(config_.solver) {
        physical_lifecycle_ = definition.lifecycle;
        formula_revisions_ = definition.formula_revisions;
        data_identities_ = definition.data_identities;
        auto collect = [&](const LocalContribution &c) {
            for (const auto &use : c.materials)
                material_uses_.emplace_back(c.name + "/" + c.test_field + "/" + use.name, use);
        };
        for (const auto &c : definition.local_contributions)
            collect(c);
        for (const auto &item : definition.accepted_metrics)
            collect(item.second);
        mode_ = solve_.resolve(groupSolveMode(systemString(config_, "solve_mode", "auto")),
                               plan_.dependencies());
        options_.tangent = tangentStrategy(systemString(config_, "tangent", "analytic"));
        options_.relative_tolerance = systemReal(config_, "newton_relative_tolerance", 1e-9);
        options_.absolute_tolerance = systemReal(config_, "newton_absolute_tolerance", 1e-12);
        options_.max_iterations = systemInteger(config_, "newton_max_iterations", 20);
        options_.max_backtracks = systemInteger(config_, "newton_max_backtracks", 12);
        options_.preconditioner_interval = systemInteger(config_, "preconditioner_interval", 1);
        options_.forcing_term = forcingTermStrategy(systemString(config_, "newton_forcing_term", "constant"));
        options_.forcing_eta_initial = systemReal(config_, "newton_forcing_eta_initial", 0.1);
        options_.forcing_eta_max = systemReal(config_, "newton_forcing_eta_max", 0.9);
        options_.forcing_gamma = systemReal(config_, "newton_forcing_gamma", 0.9);
        options_.forcing_alpha = systemReal(config_, "newton_forcing_alpha", 2.0);
        options_.preconditioner_reuse_solves = systemInteger(config_, "preconditioner_reuse_solves", 1);
        if (mode_ == GroupSolveMode::Linear &&
            (options_.forcing_term != ForcingTermStrategy::Constant ||
             options_.preconditioner_reuse_solves > 1)) {
            throw std::runtime_error("Nonlinear P2 controls cannot be used on a linear solve group: " + config_.name);
        }
        if (options_.forcing_term == ForcingTermStrategy::EisenstatWalker &&
            options_.forcing_eta_max < solver_.relative_tolerance) {
            throw std::runtime_error("forcing_eta_max cannot be smaller than solver.relative_tolerance: " + config_.name);
        }
        if (options_.preconditioner_reuse_solves > 1 && !definition.reuse_preconditioner) {
            throw std::runtime_error("preconditioner_reuse_solves > 1 conflicts with rebuild_preconditioner_each_step=true: " + config_.name);
        }
        options_.print_level = systemInteger(config_, "newton_print_level", 0);
        options_.monitor_name = config_.name;
        options_.residual_scales.assign(plan_.layout().blocks(),
                                        systemReal(config_, "residual_scale", 1.0));
        if (config_.execution.count("residual_scales"))
            options_.residual_scales = systemVector(config_, "residual_scales");
        if(config_.execution.count("field_scale"))options_.field_scales.assign(plan_.layout().blocks(),systemReal(config_,"field_scale",1.));
        if(config_.execution.count("field_scales"))options_.field_scales=systemVector(config_,"field_scales");
        for(const auto* scales:{&options_.residual_scales,&options_.field_scales})
            if((!scales->empty()&&scales->size()!=static_cast<std::size_t>(plan_.layout().blocks()))||
               std::any_of(scales->begin(),scales->end(),[](double v){return !std::isfinite(v)||v<=0.;}))
                throw std::runtime_error("Equation field/residual scales require one finite positive value per unknown");
        const std::set<std::string> preconditioners={"auto","none","jacobi","lagged_diffusion","chebyshev","block_diagonal","mass_schur","mass_schur_amg","mass_schur_chebyshev","local_ilu"};
        if(!preconditioners.count(solver_.preconditioner))throw std::runtime_error("Unsupported compiled equation preconditioner: "+solver_.preconditioner);
        if (!definition.saddle_blocks.empty() && solver_.type == "cg")
            throw std::runtime_error("CG cannot solve a declared saddle-point system");
        const bool advective = std::any_of(definition.contributions.begin(),
                                           definition.contributions.end(), [](const auto &c) {
                                               return c.kind == NumericalTerm::Convection ||
                                                      c.kind == NumericalTerm::TestConvection;
                                           });
        if ((mode_ == GroupSolveMode::Nonlinear || advective) && solver_.type == "cg")
            solver_.type = "gmres";
        if (advective && solver_.type == "minres")
            throw std::runtime_error(
                "MINRES cannot solve a declared nonsymmetric convection operator");
        solver_name_ =
            mode_ == GroupSolveMode::Linear
                ? solver_.type
                : "newton_" + systemString(config_, "tangent", "analytic") + "_" + solver_.type;
        pc_name_ = solver_.preconditioner == "none"        ? "none"
                   : solver_.preconditioner == "chebyshev" ? "lagged_diffusion_chebyshev"
                                                           : "lagged_diffusion";
        if (mode_ == GroupSolveMode::Linear)
            pc_name_ = solver_.preconditioner == "none"        ? "none"
                       : solver_.preconditioner == "chebyshev" ? "diffusion_chebyshev"
                       : assembly_ == "partial"                ? "pa_jacobi"
                                                               : "jacobi";
        if (definition.repeated_diagonal || solver_.preconditioner == "block_diagonal")
            pc_name_ = assembly_ == "partial"
                           ? (plan_.layout().parallel() ? "pa_block_amg" : "pa_block_jacobi")
                           : "block_diagonal";
        if(solver_.preconditioner=="local_ilu")pc_name_="local_diagonal_tangent_ilu"+
            std::to_string(solver_.local_ilu.fill_level)+"_"+solver_.local_ilu.reordering+"_"+
            solver_.local_ilu.triangular_solve;
        plan_.setSolverOptions(solver_);
        plan_.setNonlinearPreconditionerReuseSolves(options_.preconditioner_reuse_solves);
        plan_.setDiagnosticProbes(systemBool(config_, "operator_diagnostics", false));
        for (const auto &saddle : definition.saddle_blocks)
            multiplier_fields_.push_back(saddle.multiplier_field);
        plan_identities_["ordinary"] = plan_.identity();
        if (definition.constant_metrics.count("initialization.equilibrium.plans.ordinary.present"))
            plan_identities_["initialization.equilibrium"] = config_.name + ".equilibrium/ordinary";
        for (const auto *role : {"ordinary", "left", "right", "normalization"}) {
            const auto found = definition.constant_metrics.find(
                std::string("initialization.plans.") + role + ".present");
            if (found != definition.constant_metrics.end() && found->second != 0)
                plan_identities_[std::string("initialization.") + role] =
                    config_.name + ".initial/" + role;
        }
    }
    std::unique_ptr<StateSnapshot> checkpointState() override {
        auto tx = std::make_unique<StateTransaction>();
        tx->add("plan", plan_.checkpointState());
        if (!defer_accept_ && physical_lifecycle_) {
            auto point = physical_lifecycle_->checkpointState();
            if (!point)
                throw std::runtime_error("Lifecycle requires reversible state checkpoint");
            tx->add("physical", std::move(point));
        }
        const auto residual = residual_metrics_;
        const auto coupled = coupled_residual_;
        const bool defer_observation=defer_observation_;
        tx->add("diagnostics", stateSnapshot([this, residual, coupled, defer_observation] {
                    residual_metrics_ = residual;
                    coupled_residual_ = coupled;
                    defer_observation_=defer_observation;
                }));
        return tx;
    }
    bool solve() override {
        const std::string measurement_identity = plan_.identity();
        PerformanceContext context(measurement_identity);
        PerformanceScope measured("solve_workflow");
        plan_.snapshotExternal();
        mfem::Vector state;
        plan_.gather(state);
        if (plan_.essential().Size()) {
            mfem::Vector boundary;
            plan_.prescribed().GetSubVector(plan_.essential(), boundary);
            state.SetSubVector(plan_.essential(), boundary);
        }
        if (systemBool(config_, "check_tangent", false))
            checkTangent(state);
        bool success;
        if (mode_ == GroupSolveMode::Linear) {
            mfem::Vector rhs;
            plan_.affineRhs(rhs);
            auto &raw = plan_.affineOperator();
            mfem::ConstrainedOperator constrained(&raw, plan_.essential());
            // EliminateRHS applies the distributed operator. A rank with no
            // local constrained DOFs must still join its communication.
            if (!runtime_.allTrue(plan_.essential().Size()==0))
                constrained.EliminateRHS(plan_.prescribed(), rhs);
            auto *pc = plan_.refreshPreconditioner(plan_.essential());
            success = solve_.solveLinear(constrained, rhs, pc, solver_, state, statistics_);
        } else
            success = solve_.solveNewton(plan_, plan_.essential(), plan_.prescribed(), solver_,
                                         options_, state, statistics_, newton_);
        if (success) {
            plan_.publish(state);
            if (!defer_accept_ && !defer_observation_)
                plan_.accept(state);
            mfem::Vector residual;
            if (plan_.residual(state, EvaluationPoint::Trial, residual)) {
                residual.SetSubVector(plan_.essential(), 0.0);
                const double squared = residual * residual;
                residual_metrics_["block_residual_norm"] =
                    std::sqrt(plan_.layout().parallel() ? runtime_.sum(squared) : squared);
                for (int i = 0; i < plan_.layout().blocks(); ++i)
                    if (std::find(multiplier_fields_.begin(), multiplier_fields_.end(),
                                  plan_.fields()[i]->descriptor().name) !=
                        multiplier_fields_.end()) {
                        auto b = block(residual, plan_.layout(), i);
                        const double norm = b * b;
                        const double block_norm =
                            std::sqrt(plan_.layout().parallel() ? runtime_.sum(norm) : norm);
                        residual_metrics_["constraint_residual_norm"] = block_norm;
                    }
            }
        }
        if(!plan_.preconditionerName().empty())pc_name_=plan_.preconditionerName();
        statistics_.assembly_seconds = plan_.compilationSeconds();
        return success;
    }
    void checkTangent(const mfem::Vector &state) {
        mfem::Vector unused;
        if (!plan_.residual(state, EvaluationPoint::NewtonBase, unused))
            throw std::runtime_error("Invalid tangent base");
        cross_error_ = 0.0;
        cross_min_ = std::numeric_limits<double>::max();
        tangent_error_ = 0.0;
        for (int col = 0; col < plan_.layout().blocks(); ++col) {
            mfem::Vector direction(state.Size());
            direction.UseDevice(true);
            direction = 0.0;
            auto b = block(direction, plan_.layout(), col);
            b.Randomize(101 + col + runtime_.rank());
            b.SyncAliasMemory(direction);
            direction.SetSubVector(plan_.essential(), 0.0);
            mfem::Vector plus(state), minus(state), a, first, second;
            const double epsilon = 1e-6;
            plus.Add(epsilon, direction);
            minus.Add(-epsilon, direction);
            if (!plan_.residual(plus, EvaluationPoint::Trial, first) ||
                !plan_.residual(minus, EvaluationPoint::Trial, second))
                throw std::runtime_error("Invalid tangent perturbation");
            plan_.analyticAction(direction, a);
            first -= second;
            first /= 2 * epsilon;
            a.SetSubVector(plan_.essential(), 0.0);
            first.SetSubVector(plan_.essential(), 0.0);
            first -= a;
            auto norm = [&](const mfem::Vector &x) {
                double q = x * x;
                return std::sqrt(plan_.layout().parallel() ? runtime_.sum(q) : q);
            };
            tangent_error_ = std::max(tangent_error_, norm(first) / std::max(norm(a), 1e-30));
            for (int row = 0; row < plan_.layout().blocks(); ++row)
                if (row != col) {
                    auto actual = block(a, plan_.layout(), row);
                    double n = norm(actual);
                    if (n < 1e-20)
                        continue;
                    auto error = block(first, plan_.layout(), row);
                    cross_error_ = std::max(cross_error_, norm(error) / n);
                    cross_min_ = std::min(cross_min_, n);
                }
        }
        if (cross_min_ == std::numeric_limits<double>::max())
            cross_min_ = 0.0;
    }
    const std::string &name() const override { return config_.name; }
    const std::string &actualAssembly() const override { return assembly_; }
    const std::string &solverType() const override { return solver_name_; }
    const std::string &preconditionerType() const override {
        return plan_.preconditionerName().empty() ? pc_name_ : plan_.preconditionerName();
    }
    const SolveStatistics &statistics() const override { return statistics_; }
    std::map<std::string, std::string> planIdentities() const override { return plan_identities_; }
    void writeDiagnostics(const std::filesystem::path &path) const override {
        plan_.writeDiagnostics(path);
    }
    std::vector<Field *> fields() const override { return plan_.fields(); }
    bool requiresOuterIteration() const override { return plan_.requiresOuterIteration(); }
    void beginIteration() override { defer_observation_=true; }
    void finishIteration() override {
        defer_observation_=false;
        if(!defer_accept_){mfem::Vector state;plan_.gather(state);plan_.accept(state);}
    }
    std::unique_ptr<StateSnapshot> prepareCouplingResidual() override {
        auto restore = std::make_unique<StateTransaction>(true);
        restore->add("coupling_residual", plan_.checkpointState());
        for (auto* field : plan_.fields())
            restore->add("coupling_residual_field." + field->descriptor().name,
                         field->checkpointState());
        plan_.snapshotExternal();
        if (plan_.essential().Size()) {
            mfem::Vector state, boundary;
            plan_.gather(state);
            plan_.prescribed().GetSubVector(plan_.essential(), boundary);
            state.SetSubVector(plan_.essential(), boundary);
            plan_.publish(state);
        }
        return restore;
    }
    std::optional<double> scaledCouplingResidual() override {
        if (!requiresOuterIteration())
            return std::nullopt;
        StateTransaction restore(true);
        restore.add("coupling_residual",plan_.checkpointState());
        for (auto* field : plan_.fields())
            restore.add("coupling_residual_field." + field->descriptor().name, field->checkpointState());
        // Deferred plans first establish their constraints at this boundary.
        plan_.snapshotExternal();
        mfem::Vector state, r;
        plan_.gather(state);
        // Match the admissible state used by the subsolve, including at the
        // initial monitor before any solution has published Dirichlet values.
        // Publish transactionally so self-Snapshot materials see that same state.
        if (plan_.essential().Size()) {
            mfem::Vector boundary;
            plan_.prescribed().GetSubVector(plan_.essential(), boundary);
            state.SetSubVector(plan_.essential(), boundary);
            plan_.publish(state);
            plan_.snapshotExternal();
        }
        if (!plan_.residual(state, EvaluationPoint::Trial, r))
            return std::numeric_limits<double>::infinity();
        r.SetSubVector(plan_.essential(), 0.0);
        double sum = 0;
        for (int i = 0; i < plan_.layout().blocks(); ++i) {
            auto b = block(r, plan_.layout(), i);
            sum += (b * b) / (options_.residual_scales[i] * options_.residual_scales[i]);
        }
        const double value=std::sqrt(plan_.layout().parallel() ? runtime_.sum(sum) : sum);
        restore.restore();
        coupled_residual_ = value;
        return coupled_residual_;
    }
    std::optional<SteadyAssessment> assessSteadyState() override {
        mfem::Vector raw;if(!plan_.steadyResidual(raw))return SteadyAssessment{INFINITY,INFINITY};
        mfem::Vector free(raw);free.SetSubVector(plan_.essential(),0.);SteadyAssessment result;
        auto sum=[&](double x){return plan_.layout().parallel()?runtime_.sum(x):x;};
        for(int row=0;row<plan_.layout().blocks();++row) {
            auto r=block(raw,plan_.layout(),row),f=block(free,plan_.layout(),row);
            const double norm=std::sqrt(sum(f*f)),reference=options_.residual_scales[row],total=sum(r.Sum()),defect=sum(f.Sum()),reaction=total-defect;
            const double balance=std::abs(defect)/std::max({reference,std::abs(total),std::abs(reaction)});
            result.residual=std::max(result.residual,norm/reference);result.balance=std::max(result.balance,balance);
            const auto prefix="steady."+plan_.layout().fieldNames()[row]+".";
            residual_metrics_[prefix+"free_residual_l2"]=norm;residual_metrics_[prefix+"scaled_residual"]=norm/reference;
            residual_metrics_[prefix+"balance"]=balance;residual_metrics_[prefix+"dirichlet_reaction"]=reaction;
        }
        return result;
    }
    std::map<std::string, double> diagnostics() const override {
        const auto plan_metrics = plan_.diagnostics();
        auto result = plan_metrics;
        result["plans.ordinary.present"] = 1;
        int inner_index = 0;
        for (const auto &row : newton_.inner) {
            const auto prefix = "newton_inner." + std::to_string(inner_index++) + ".";
            result[prefix + "solve_call"] = row.solve_call;
            result[prefix + "iteration"] = row.iteration;
            result[prefix + "linear_iterations"] = row.linear_iterations;
            result[prefix + "residual"] = row.residual;
            result[prefix + "linear_final_norm"] = row.linear_final_norm;
            result[prefix + "preconditioner_updated"] = row.preconditioner_updated;
            result[prefix + "backtracks"] = row.backtracks;
            result[prefix + "solve_seconds"] = row.solve_seconds;
            result[prefix + "converged"] = row.linear_converged;
            result[prefix + "linear_relative_tolerance"] = row.linear_relative_tolerance;
        }
        for (const auto &item : plan_metrics)
            if (planTelemetry(item.first))
                result["plans.ordinary." + item.first] = item.second;
        result.insert(residual_metrics_.begin(), residual_metrics_.end());
        if (coupled_residual_)
            result["coupled_scaled_residual"] = *coupled_residual_;
        result.insert({{"operator_precision_bits", 64},
                       {"qdata_precision_bits", 64},
                       {"linear_fast_path", mode_ == GroupSolveMode::Linear ? 1.0 : 0.0},
                       {"newton_iterations", newton_.iterations},
                       {"newton_residual_evaluations", newton_.residual_evaluations},
                       {"newton_backtracks", newton_.backtracks},
                       {"newton_preconditioner_updates", newton_.preconditioner_updates},
                       {"newton_scaled_residual", newton_.scaled_residual},
                       {"tangent_direction_relative_error", tangent_error_},
                       {"tangent_cross_relative_error", cross_error_},
                       {"tangent_cross_minimum_norm", cross_min_},
                       {"preconditioner_chebyshev_order",
                        solver_.preconditioner == "chebyshev" ? solver_.chebyshev_order : 0}});
        return result;
    }
    std::map<std::string, std::string> plan_identities_, formula_revisions_, data_identities_;
    std::vector<std::pair<std::string, MaterialUse>> material_uses_;
    std::shared_ptr<EquationLifecycle> physical_lifecycle_;
    SystemConfig config_;
    RuntimeContext &runtime_;
    std::string assembly_;
    DiscretePlan plan_;
    SolveGroup solve_;
    SolverConfig solver_;
    NewtonOptions options_;
    GroupSolveMode mode_;
    SolveStatistics statistics_;
    NewtonStatistics newton_;
    std::string solver_name_, pc_name_;
    bool defer_accept_ = false;
    bool defer_observation_ = false;
    double tangent_error_ = 0, cross_error_ = 0, cross_min_ = 0;
    std::optional<double> coupled_residual_;
    std::map<std::string, double> residual_metrics_;
    std::vector<std::string> multiplier_fields_;
};

class CompiledTransientSystem final : public TransientSystem {
  public:
    CompiledTransientSystem(const SystemConfig &config, EquationDefinition definition,
                            FieldRegistry &fields, RuntimeContext &runtime)
        : equation_(config, definition, fields, runtime),
          order_(systemInteger(config, "bdf_order", definition.default_time_order)),
          lifecycle_(definition.lifecycle), deferred_(definition.defer_compilation) {
        if (order_ < 1 || order_ > 3)
            throw std::runtime_error("BDF order requires 1, 2, or 3");
        if(equation_.plan_.hasLocalStorage()&&order_!=1)throw std::runtime_error("Local nonlinear/cross-field storage supports BDF1 only");
        equation_.defer_accept_ = true;
    }
    const std::string &name() const override { return equation_.name(); }
    const std::string &actualAssembly() const override { return equation_.actualAssembly(); }
    const std::string &solverType() const override { return equation_.solverType(); }
    const std::string &preconditionerType() const override {
        return equation_.preconditionerType();
    }
    const SolveStatistics &statistics() const override { return equation_.statistics(); }
    std::map<std::string, std::string> planIdentities() const override {
        return equation_.planIdentities();
    }
    void writeDiagnostics(const std::filesystem::path &path) const override {
        equation_.writeDiagnostics(path);
    }
    std::vector<Field *> fields() const override { return equation_.fields(); }
    bool requiresOuterIteration() const override { return equation_.requiresOuterIteration(); }
    std::unique_ptr<StateSnapshot> prepareCouplingResidual() override {
        return equation_.prepareCouplingResidual();
    }
    std::optional<double> scaledCouplingResidual() override {
        return equation_.scaledCouplingResidual();
    }
    std::optional<SteadyAssessment> assessSteadyState() override { return equation_.assessSteadyState(); }
    std::map<std::string, double> diagnostics() const override {
        auto d = equation_.diagnostics();
        d["bdf_order"] = active_order_;
        d["bdf_order_max"] = order_;
        d["bdf_order_active"] = active_order_;
        d["accepted_material_revision"] = revision_;
        return d;
    }
    std::unique_ptr<StateSnapshot> checkpointState() override {
        auto tx = std::make_unique<StateTransaction>();
        tx->add("equation", equation_.checkpointState());
        const auto history = history_;
        const auto snapshot = snapshot_;
        const double dt = dt_, old_dt = old_dt_;
        const auto revision = revision_, old_revision = old_revision_,
                   accepted_version = old_accepted_version_;
        const int active = active_order_, old_order = old_order_;
        const auto accepted_fields = accepted_fields_;
        tx->add("history",
                stateSnapshot([this, history, snapshot, dt, old_dt, revision, old_revision,
                               accepted_version, active, old_order, accepted_fields] {
                    history_ = history;
                    snapshot_ = snapshot;
                    dt_ = dt;
                    old_dt_ = old_dt;
                    revision_ = revision;
                    old_revision_ = old_revision;
                    old_accepted_version_ = accepted_version;
                    active_order_ = active;
                    old_order_ = old_order;
                    accepted_fields_ = accepted_fields;
                }));
        if (lifecycle_) {
            auto point = lifecycle_->checkpointState();
            if (!point) {
                tx->release();
                throw std::runtime_error(
                    "Lifecycle requires reversible checkpointState for workflow transactions");
            }
            tx->add("physical", std::move(point));
        }
        return tx;
    }
    void setupTime(const TimeState &t) override {
        PerformanceScope scope("lifecycle.setup");
        if (lifecycle_)
            lifecycle_->setup(t);
        for (auto *f : fields())
            f->space().GetMesh()->EnsureNodes();
        equation_.plan_.setTime(t.time);
        if (!deferred_)
            equation_.plan_.snapshotExternal();
        mfem::Vector state;
        equation_.plan_.gather(state);
        mfem::Vector p;
        equation_.plan_.prescribed().GetSubVector(equation_.plan_.essential(), p);
        state.SetSubVector(equation_.plan_.essential(), p);
        equation_.plan_.publish(state);
        history_.initialize(state);
        equation_.plan_.accept(state);
    }
    void setupRestart(const TimeState &t) override {
        PerformanceScope scope("lifecycle.setup");
        if (lifecycle_)
            lifecycle_->setup(t);
        for (auto *f : fields())
            f->space().GetMesh()->EnsureNodes();
        equation_.plan_.setTime(t.time);
        if (!deferred_)
            equation_.plan_.snapshotExternal();
    }
    void prepareSteadyState(double time) override {
        equation_.plan_.setTime(time);
        mfem::Vector zero_history(equation_.plan_.layout().algebraOffsets().Last());
        zero_history.UseDevice(true);
        zero_history = 0.0;
        equation_.plan_.setTimeDerivative(0.0, zero_history);
    }
    bool solveSteadyState(double time) override {
        prepareSteadyState(time);
        return equation_.solve();
    }
    bool beginStep(const TimeState &state) override {
        PerformanceScope scope("lifecycle.begin");
        if(!equation_.plan_.localStorageReady())equation_.plan_.commitLocalStorage();
        equation_.plan_.beginLocalStorageStep();
        old_accepted_version_ = equation_.plan_.versions().accepted;
        accepted_fields_.clear();
        for (auto *f : fields())
            accepted_fields_.push_back(f->checkpointAccepted());
        snapshot_ = history_.values();
        old_dt_ = dt_;
        old_revision_ = revision_;
        old_order_ = active_order_;
        return !lifecycle_ || lifecycle_->begin(state);
    }
    bool prepareStep(const TimeState &time) override {
        PerformanceScope scope("lifecycle.prepare");
        return !lifecycle_ || lifecycle_->prepare(time);
    }
    bool advanceStep(TimeState &time) override {
        collective([&] {
            PerformanceScope scope("lifecycle.before");
            if (lifecycle_)
                lifecycle_->before(time);
        });
        auto bdf = selectFixedStepBdf(order_, static_cast<int>(history_.size()) - 1, dt_, time.dt);
        active_order_ = bdf.order;
        mfem::Vector previous(history_.at(0));
        previous *= -bdf.coefficient[1] / time.dt;
        for (int j = 2; j <= bdf.order; ++j)
            previous.Add(-bdf.coefficient[j] / time.dt, history_.at(j - 1));
        equation_.plan_.setTime(time.time + time.dt);
        equation_.plan_.setTimeDerivative(bdf.coefficient[0] / time.dt, previous);
        const bool success = equation_.solve();
        if (success && lifecycle_)
            collective([&] {
                PerformanceScope scope("lifecycle.after");
                mfem::Vector state;
                equation_.plan_.gather(state);
                if (lifecycle_->requiresStepData())
                    lifecycle_->after(time,
                                      equation_.plan_.stepData(history_.at(0), state, time.dt));
                else
                    lifecycle_->after(time, TransientStepData{});
            });
        return success;
    }
    void acceptStep(const TimeState &time) override {
        PerformanceScope scope("lifecycle.accept");
        if (lifecycle_)
            lifecycle_->accept(time);
    }
    void commitStep(const TimeState &time) override {
        PerformanceScope scope("lifecycle.commit");
        mfem::Vector state;
        equation_.plan_.gather(state);
        collective([&] { equation_.plan_.accept(state); });
        collective([&] { equation_.plan_.commitLocalStorage(); });
        if (dt_ > 0 && !equalFixedStep(dt_, time.dt))
            history_.initialize(snapshot_.front());
        history_.accept(state);
        dt_ = time.dt;
        ++revision_;
        if (lifecycle_)
            lifecycle_->commit(time);
    }
    void resetTrial(const TimeState &time) override {
        // Fields retain the latest coupling iterate. Neither BDF vector history
        // nor local response history is modified until the whole step commits.
        if (lifecycle_)
            lifecycle_->resetTrial(time);
    }
    void restoreTrial(const TimeState &time) {
        if (snapshot_.empty())
            return;
        for (std::size_t i = 0; i < accepted_fields_.size(); ++i)
            fields()[i]->restoreAccepted(accepted_fields_[i]);
        equation_.plan_.publish(snapshot_.front());
        history_.restore(snapshot_, snapshot_.front());
        dt_ = old_dt_;
        revision_ = old_revision_;
        active_order_ = old_order_;
        equation_.plan_.setTime(time.time);
        equation_.plan_.accept(snapshot_.front(), false);
        equation_.plan_.restoreAcceptedVersion(old_accepted_version_);
    }
    void rejectStep(const TimeState &time) override {
        restoreTrial(time);
        if (lifecycle_)
            lifecycle_->reject(time);
    }
    void rollbackStep(const TimeState &time) override {
        rejectStep(time);
        if (lifecycle_)
            lifecycle_->rollback(time);
    }
    std::map<std::string, std::string> checkpointMetadata() const override {
        auto result =
            lifecycle_ ? lifecycle_->checkpointMetadata() : std::map<std::string, std::string>{};
        for (const auto &v : equation_.formula_revisions_)
            result["formula_revision." + v.first] = v.second;
        return result;
    }
    std::map<std::string, std::string> checkpointIdentity() const override {
        auto result =
            lifecycle_ ? lifecycle_->checkpointIdentity() : std::map<std::string, std::string>{};
        for (const auto &v : equation_.formula_revisions_)
            result["formula_revision." + v.first] = v.second;
        for (const auto &v : equation_.data_identities_)
            result["data_identity." + v.first] = v.second;
        for (const auto &v : equation_.material_uses_) {
            const auto key = "material_use." + v.first, value = materialUseIdentity(v.second);
            const auto inserted = result.emplace(key, value);
            if (!inserted.second && inserted.first->second != value)
                throw std::runtime_error("Conflicting checkpoint material use: " + key);
        }
        return result;
    }
    void saveState(const std::filesystem::path &directory) const override {
        if (lifecycle_)
            lifecycle_->save(directory);
        equation_.plan_.saveLocalStorage(directory);
        std::ofstream out(directory / "state_bdf.txt");
        out << history_.size() << ' ' << std::setprecision(17) << dt_ << ' ' << revision_ << ' '
            << active_order_ << '\n';
        if (!out)
            throw std::runtime_error("Cannot save compiled equation state");
        for (std::size_t j = 0; j < history_.size(); ++j)
            saveVectorState(directory / ("state_" + std::to_string(j) + ".vec"),
                            history_.at(j));
    }
    void loadState(const std::filesystem::path &directory, const TimeState &time) override {
        if (lifecycle_)
            lifecycle_->load(directory, time);
        equation_.plan_.loadLocalStorage(directory);
        std::ifstream in(directory / "state_bdf.txt");
        std::size_t count = 0;
        in >> count >> dt_ >> revision_ >> active_order_;
        if (!in || count < 1 || count > history_.capacity() || !(dt_ > 0) || !std::isfinite(dt_) ||
            active_order_ < 1 || active_order_ > order_)
            throw std::runtime_error("Invalid BDF restart metadata");
        std::vector<mfem::Vector> data;
        for (std::size_t j = 0; j < count; ++j)
            data.push_back(loadVectorState(directory / ("state_" + std::to_string(j) + ".vec"),
                                           equation_.plan_.layout().algebraOffsets().Last()));
        mfem::Vector state(data.front());
        equation_.plan_.publish(state);
        history_.restore(std::move(data), state);
        equation_.plan_.setTime(time.time);
        if(equation_.plan_.hasLocalStorage()&&history_.size()>1) {
            mfem::Vector previous(history_.at(1));previous/=dt_;equation_.plan_.setTimeDerivative(1./dt_,previous);
        }
        // Observation samples and counters were restored by lifecycle_->load.
        // Rebuild accepted response caches without emitting another accepted
        // event or advancing the restored observation difference baseline.
        equation_.plan_.accept(state, false);
    }

  private:
    void collective(const std::function<void()> &action) {
        bool ok = true;
        std::string message;
        try {
            action();
        } catch (const std::exception &e) {
            ok = false;
            message = e.what();
        }
        if (!equation_.runtime_.allTrue(ok))
            throw std::runtime_error("Lifecycle phase failed collectively: " + message);
    }
    CompiledSystem equation_;
    int order_, active_order_ = 0, old_order_ = 0;
    std::shared_ptr<EquationLifecycle> lifecycle_;
    bool deferred_;
    std::vector<Field::AcceptedState> accepted_fields_;
    VectorHistory history_;
    std::vector<mfem::Vector> snapshot_;
    double dt_ = 0, old_dt_ = 0;
    std::uint64_t revision_ = 0, old_revision_ = 0, old_accepted_version_ = 0;
};

class CompiledEigenSystem final : public CompiledSystem, public EigenSystem {
  public:
    CompiledEigenSystem(const SystemConfig &config, EquationDefinition definition,
                        FieldRegistry &fields, RuntimeContext &runtime)
        : CompiledSystem(config, definition, fields, runtime),
          definition_(*definition.eigenproblem),
          left_(definition_.left, fields, runtime, assembly_, plan_.cache(), config.name + "/left"),
          right_(definition_.right, fields, runtime, assembly_, plan_.cache(),
                 config.name + "/right") {
        if (left_.layout().fieldNames() != right_.layout().fieldNames())
            throw std::runtime_error("Eigenproblem operators require the same fields");
        left_.setSolverOptions(config.solver);
        left_.setDiagnosticProbes(systemBool(config, "operator_diagnostics", false));
        if (!definition_.normalization.empty()) {
            EquationDefinition weight;
            weight.fields = definition_.left.fields;
            weight.contributions = definition_.normalization;
            normalization_ =
                std::make_unique<DiscretePlan>(std::move(weight), fields, runtime, assembly_,
                                               nullptr, config.name + "/normalization");
        }
    }
    std::unique_ptr<StateSnapshot> checkpointState() override {
        auto tx = std::make_unique<StateTransaction>();
        tx->add("ordinary", CompiledSystem::checkpointState());
        tx->add("left", left_.checkpointState());
        tx->add("right", right_.checkpointState());
        if (normalization_)
            tx->add("normalization", normalization_->checkpointState());
        const auto vector = eigenvector_;
        const auto metrics = operator_metrics_;
        const auto stats = eigen_stats_;
        tx->add("eigenstate", stateSnapshot([this, vector, metrics, stats] {
                    eigenvector_ = vector;
                    operator_metrics_ = metrics;
                    eigen_stats_ = stats;
                    A_.reset();
                    B_.reset();
                    preconditioner_ = nullptr;
                }));
        return tx;
    }
    void prepareEigenproblem() override {
        PerformanceScope measured("eigen.prepare");
        left_.snapshotExternal();
        right_.snapshotExternal();
        if (normalization_)
            normalization_->snapshotExternal();
        mfem::Vector unused;
        left_.affineRhs(unused);
        right_.affineRhs(unused);
        left_.gather(eigenvector_);
        A_ =
            std::make_unique<mfem::ConstrainedOperator>(&left_.affineOperator(), left_.essential());
        B_ = std::make_unique<mfem::ConstrainedOperator>(
            &right_.affineOperator(), left_.essential(), false, mfem::Operator::DIAG_ZERO);
        preconditioner_ = left_.refreshPreconditioner(left_.essential());
        if (systemBool(config_, "operator_diagnostics", false))
            collectOperatorDiagnostics();
    }
    std::map<std::string, std::string> planIdentities() const override {
        auto ids = CompiledSystem::planIdentities();
        ids["left"] = left_.identity();
        ids["right"] = right_.identity();
        if (normalization_)
            ids["normalization"] = normalization_->identity();
        return ids;
    }
    const mfem::Operator &eigenOperatorA() const override { return *A_; }
    const mfem::Operator &eigenOperatorB() const override { return *B_; }
    mfem::Vector &eigenvector() override { return eigenvector_; }
    bool solveEigenOperatorA(const mfem::Vector &rhs, mfem::Vector &result) override {
        PerformanceContext context(left_.identity());
        SolveGroup solve(left_.layout(), runtime_);
        return solve.solveLinear(*A_, rhs, preconditioner_, solver_, result, statistics_);
    }
    void completeEigenproblem(const EigenSolveStatistics &statistics) override {
        eigen_stats_ = statistics;
        if (normalization_) {
            mfem::Vector weights;
            normalization_->affineRhs(weights);
            const double total = runtime_.sum(weights * eigenvector_);
            if (!std::isfinite(total) || total == 0.0)
                throw std::runtime_error("Invalid eigenstate normalization functional");
            eigenvector_ *= definition_.normalization_value / total;
        }
        left_.publish(eigenvector_);
        statistics_.converged = statistics.converged;
        statistics_.final_norm = statistics.residual_norm;
        plan_.publish(eigenvector_);
        plan_.accept(eigenvector_);
        statistics_.assembly_seconds = plan_.compilationSeconds() + left_.compilationSeconds() +
                                       right_.compilationSeconds() +
                                       (normalization_ ? normalization_->compilationSeconds() : 0);
    }
    std::map<std::string, double> diagnostics() const override {
        auto d = CompiledSystem::diagnostics();
        d.insert(operator_metrics_.begin(), operator_metrics_.end());
        d["plans.normalization.present"] = normalization_ ? 1 : 0;
        auto append = [&](const char *role, const DiscretePlan &plan) {
            d[std::string("plans.") + role + ".present"] = 1;
            for (const auto &item : plan.diagnostics())
                if (planTelemetry(item.first))
                    d[std::string("plans.") + role + "." + item.first] = item.second;
        };
        append("left", left_);
        append("right", right_);
        if (normalization_)
            append("normalization", *normalization_);
        if (eigen_stats_.iterations == 0)
            return d;
        d["k_effective"] = eigen_stats_.eigenvalue;
        d["eigenvalue"] = eigen_stats_.eigenvalue;
        d["eigen_residual"] = eigen_stats_.residual_norm;
        d["eigen_residual_norm"] = eigen_stats_.residual_norm;
        d["eigenvalue_change"] = eigen_stats_.eigenvalue_change;
        d["eigen_linear_iterations"] = statistics_.iterations;
        const auto diagonal = d.find("plans.left.assembly_unique_group_diagonals");
        if (diagonal != d.end())
            d["assembly_unique_group_diagonals"] = diagonal->second;
        d["eigen_iterations"] = eigen_stats_.iterations;
        return d;
    }

  private:
    void collectOperatorDiagnostics() {
        auto norm = [this](const mfem::Vector &x) {
            return std::sqrt(
                std::max(0.0, left_.layout().parallel() ? runtime_.sum(x * x) : x * x));
        };
        mfem::Vector input(eigenvector_), a, b, raw, rhs, preconditioned(eigenvector_.Size()),
            solution(eigenvector_.Size()), residual(eigenvector_.Size());
        const double length = norm(input);
        if (!std::isfinite(length) || length == 0)
            throw std::runtime_error("Operator diagnostic input must be finite and nonzero");
        input /= length;
        a.SetSize(input.Size());
        b.SetSize(input.Size());
        a.UseDevice(true);
        b.UseDevice(true);
        A_->Mult(input, a);
        B_->Mult(input, b);
        operator_metrics_["diagnostic_input_norm"] = norm(input);
        operator_metrics_["diagnostic_loss_norm"] = norm(a);
        operator_metrics_["diagnostic_production_norm"] = norm(b);
        plan_.snapshotExternal();
        plan_.affineRhs(rhs);
        operator_metrics_["diagnostic_source_norm"] = norm(rhs);
        if (definition_.audit_combination[0] != 0 || definition_.audit_combination[1] != 0) {
            plan_.affineOperator().Mult(input, raw);
            operator_metrics_["diagnostic_fixed_source_operator_norm"] = norm(raw);
            raw.Add(-definition_.audit_combination[0], a);
            raw.Add(-definition_.audit_combination[1], b);
            operator_metrics_["diagnostic_fixed_source_composition_error"] = norm(raw);
        }
        if (preconditioner_)
            preconditioner_->Mult(b, preconditioned);
        else
            preconditioned = b;
        operator_metrics_["diagnostic_preconditioned_rhs_norm"] = norm(preconditioned);
        solution = 0.0;
        SolveStatistics stats;
        SolveGroup solve(left_.layout(), runtime_);
        const bool success = solve.solveLinear(*A_, b, preconditioner_, solver_, solution, stats);
        A_->Mult(solution, residual);
        residual -= b;
        operator_metrics_["diagnostic_first_loss_solution_norm"] = norm(solution);
        operator_metrics_["diagnostic_first_loss_residual_norm"] = norm(residual);
        operator_metrics_["diagnostic_first_loss_iterations"] = stats.iterations;
        operator_metrics_["diagnostic_first_loss_converged"] = success ? 1 : 0;
        auto diagonal = left_.diagnostics();
        for (const auto &item : diagonal)
            if (item.first.find("diagnostic_pa_diagonal_") == 0)
                operator_metrics_[item.first] = item.second;
    }
    std::map<std::string, double> operator_metrics_;
    EigenProblemDefinition definition_;
    DiscretePlan left_, right_;
    std::unique_ptr<DiscretePlan> normalization_;
    mfem::Vector eigenvector_;
    std::unique_ptr<mfem::ConstrainedOperator> A_, B_;
    mfem::Solver *preconditioner_ = nullptr;
    EigenSolveStatistics eigen_stats_;
};
} // namespace

std::unique_ptr<LinearSystem> buildEquationSystem(const SystemConfig &config,
                                                  EquationDefinition definition,
                                                  FieldRegistry &fields, RuntimeContext &runtime,
                                                  bool transient) {
    if (definition.initial_state) {
        const auto initialization = definition.initial_state;
        definition.initial_state.reset();
        if (!initialization->eigenproblem)
            throw std::runtime_error("Initial-state plan requires an eigenproblem");
        auto initial = initialization->eigenproblem->left;
        initial.eigenproblem = initialization->eigenproblem;
        auto options = config;
        options.name = config.name + ".initial";
        options.execution["solve_mode"] = std::string("linear");
        options.solver.type = "gmres";
        auto system =
            std::make_unique<CompiledEigenSystem>(options, std::move(initial), fields, runtime);
        system->prepareEigenproblem();
        auto statistics = EigenSolver::solvePower(
            system->eigenOperatorA(), system->eigenOperatorB(), system->eigenvector(), runtime,
            [&system](const auto &rhs, auto &x) { return system->solveEigenOperatorA(rhs, x); },
            initialization->eigenproblem->options);
        if (!statistics.converged)
            throw std::runtime_error("Initial eigenproblem did not converge");
        system->completeEigenproblem(statistics);
        const double k = statistics.eigenvalue;
        auto scale = [k](EquationDefinition &equation, const std::vector<std::string> &names) {
            for (const auto &name : names) {
                bool found = false;
                for (auto &c : equation.contributions)
                    if (c.name == name) {
                        c.scale /= k;
                        found = true;
                    }
                if (!found)
                    throw std::runtime_error(
                        "Initial-state scaling references an unknown contribution: " + name);
            }
        };
        scale(definition, initialization->scale_by_eigenvalue);
        for (const auto &metric : system->diagnostics())
            if (metric.first.rfind("plans.", 0) == 0)
                definition.constant_metrics["initialization." + metric.first] = metric.second;
        definition.constant_metrics["initial_eigenvalue"] = k;
        definition.constant_metrics["initial_eigen_residual"] = statistics.residual_norm;
        if (initialization->equilibrium) {
            auto equilibrium = *initialization->equilibrium;
            scale(equilibrium, initialization->equilibrium_scale_by_eigenvalue);
            auto equilibrium_options = options;
            equilibrium_options.name = config.name + ".equilibrium";
            auto problem =
                buildEquationSystem(equilibrium_options, std::move(equilibrium), fields, runtime);
            if (!problem->solve())
                throw std::runtime_error("Initial equilibrium projection did not converge");
            for (const auto &metric : problem->diagnostics())
                if (metric.first.rfind("plans.", 0) == 0)
                    definition.constant_metrics["initialization.equilibrium." + metric.first] =
                        metric.second;
        }
    }
    if (definition.eigenproblem)
        return std::make_unique<CompiledEigenSystem>(config, std::move(definition), fields,
                                                     runtime);
    if (transient) {
        auto options = config;
        return std::make_unique<CompiledTransientSystem>(options, std::move(definition), fields,
                                                         runtime);
    }
    return std::make_unique<CompiledSystem>(config, std::move(definition), fields, runtime);
}
std::unique_ptr<LinearSystem> buildEquationGroup(const SolveConfig::Group &group,
                                                 const std::vector<const SystemConfig *> &configs,
                                                 std::vector<EquationDefinition> definitions,
                                                 FieldRegistry &fields, RuntimeContext &runtime,
                                                 bool transient) {
    if (configs.empty() || definitions.size() != configs.size())
        throw std::runtime_error("Invalid solve group declarations");
    auto config = *configs.front();
    config.name = group.name;
    config.execution["solve_mode"] = group.solve_mode;
    config.solver = group.solver.value_or(config.solver);
    if (group.newton.tangent)
        config.execution["tangent"] = *group.newton.tangent;
    auto number = [](double x) {
        std::ostringstream out;
        out << std::setprecision(17) << x;
        return out.str();
    };
    if (group.newton.relative_tolerance)
        config.execution["newton_relative_tolerance"] = *group.newton.relative_tolerance;
    if (group.newton.absolute_tolerance)
        config.execution["newton_absolute_tolerance"] = *group.newton.absolute_tolerance;
    if (group.newton.max_iterations)
        config.execution["newton_max_iterations"] = double(*group.newton.max_iterations);
    if (group.newton.max_backtracks)
        config.execution["newton_max_backtracks"] = double(*group.newton.max_backtracks);
    if (group.newton.print_level)
        config.execution["newton_print_level"] = double(*group.newton.print_level);
    if (group.newton.preconditioner_interval)
        config.execution["preconditioner_interval"] =
            double(*group.newton.preconditioner_interval);
    if (group.newton.forcing_term)
        config.execution["newton_forcing_term"] = *group.newton.forcing_term;
    if (group.newton.forcing_eta_initial)
        config.execution["newton_forcing_eta_initial"] = *group.newton.forcing_eta_initial;
    if (group.newton.forcing_eta_max)
        config.execution["newton_forcing_eta_max"] = *group.newton.forcing_eta_max;
    if (group.newton.forcing_gamma)
        config.execution["newton_forcing_gamma"] = *group.newton.forcing_gamma;
    if (group.newton.forcing_alpha)
        config.execution["newton_forcing_alpha"] = *group.newton.forcing_alpha;
    if (group.newton.preconditioner_reuse_solves)
        config.execution["preconditioner_reuse_solves"] =
            double(*group.newton.preconditioner_reuse_solves);
    validateExecutionParameters(config);
    EquationDefinition combined;
    std::vector<std::function<std::map<std::string, double>(const FieldRegistry &)>> diagnostics;
    std::vector<std::function<void(double)>> preparations;
    std::vector<std::function<void(double, const FieldRegistry &)>> observers;
    std::vector<std::function<void(const std::filesystem::path &)>> writers;
    std::vector<std::function<void(double, const std::map<std::string, double> &)>> value_observers;
    auto lifecycle = std::make_shared<CompositeEquationLifecycle>(runtime);
    bool has_lifecycle = false;
    std::vector<std::pair<std::string, std::function<std::unique_ptr<StateSnapshot>()>>>
        checkpoints;
    int time_order = -1;
    const bool scale_fields=std::any_of(configs.begin(),configs.end(),[](const auto* c){return c->execution.count("field_scale")||c->execution.count("field_scales");});
    auto synchronized = [&runtime](const std::string &member, const std::function<void()> &action) {
        bool ok = true;
        std::string message;
        try {
            action();
        } catch (const std::exception &e) {
            ok = false;
            message = e.what();
        }
        if (!runtime.allTrue(ok))
            throw std::runtime_error("Member callback failed collectively: " + member + " " +
                                     message);
    };

    for (std::size_t i = 0; i < definitions.size(); ++i) {
        auto &d = definitions[i];
        for (const auto &v : d.formula_revisions) {
            const auto added = combined.formula_revisions.emplace(v);
            if (!added.second && added.first->second != v.second)
                throw std::runtime_error("Conflicting group formula revision: " + v.first);
        }
        const auto prefix = memberIdentity(configs[i]->name) + ".";
        for (const auto &v : d.data_identities)
            combined.data_identities.emplace(prefix + v.first, v.second);
        std::set<std::string> contribution_names;
        auto identify = [&](auto &contributions, const std::string &kind) {
            int index = 0;
            for (auto &c : contributions) {
                if (c.name.empty())
                    c.name = kind + "#" + std::to_string(index);
                ++index;
                if (!contribution_names.insert(c.name).second)
                    throw std::runtime_error("Duplicate member contribution: " + prefix + c.name);
            }
        };
        identify(d.contributions, "native");
        identify(d.local_contributions, "local");
        identify(d.structured_contributions, "structured");
        if (configs[i]->assembly != configs.front()->assembly)
            throw std::runtime_error("Group contributions require a common assembly selection");
        if (d.eigenproblem || d.initial_state)
            throw std::runtime_error("Grouped eigenstate initialization requires an explicit "
                                     "whole-group initial-state definition");
        if (i && d.local_algebra != combined.local_algebra)
            throw std::runtime_error("A solve group requires a common algebra policy");
        combined.defer_compilation = combined.defer_compilation || d.defer_compilation;
        combined.local_algebra = d.local_algebra;
        combined.reuse_preconditioner = combined.reuse_preconditioner && d.reuse_preconditioner;
        if (d.lifecycle && definitions.size() > 1 && !d.lifecycle->memberScoped())
            throw std::runtime_error("This equation has field-local lifecycle diagnostics; provide "
                                     "a group-aware lifecycle adapter before grouping it");
        if (d.lifecycle) {
            lifecycle->add(configs[i]->name, d.lifecycle, d.fields);
            has_lifecycle = true;
        }
        if (d.checkpoint_state)
            checkpoints.emplace_back(prefix, d.checkpoint_state);
        if (d.prepare_coefficients) {
            auto fn = d.prepare_coefficients;
            preparations.push_back(
                [fn, synchronized, prefix](double t) { synchronized(prefix, [&] { fn(t); }); });
        }
        if (d.observe_accepted) {
            auto fn = d.observe_accepted;
            observers.push_back([fn, synchronized, prefix](double t, const auto &fields) {
                synchronized(prefix, [&] { fn(t, fields); });
            });
        }
        if (d.write_diagnostics) {
            auto fn = d.write_diagnostics;
            const auto member = memberIdentity(configs[i]->name);
            writers.push_back([fn, member](const auto &path) {
                auto own = path / member;
                std::filesystem::create_directories(own);
                fn(own);
            });
        }
        if (d.observe_values) {
            auto fn = d.observe_values;
            value_observers.push_back([fn, prefix, synchronized](double t, const auto &values) {
                std::map<std::string, double> own;
                for (const auto &item : values)
                    if (item.first.compare(0, prefix.size(), prefix) == 0)
                        own[item.first.substr(prefix.size())] = item.second;
                synchronized(prefix, [&] { fn(t, own); });
            });
        }
        for (const auto &m : d.accepted_metrics)
            combined.accepted_metrics[prefix + m.first] = m.second;
        for (const auto &m : d.residual_balances)
            combined.residual_balances[prefix + m.first] = m.second;
        for (const auto &m : d.integral_observables)
            combined.integral_observables[prefix + m.first] = m.second;
        for (const auto &m : d.constant_metrics)
            combined.constant_metrics[prefix + m.first] = m.second;
        for (auto c : d.structured_contributions) {
            c.name = prefix + c.name;
            combined.structured_contributions.push_back(std::move(c));
        }
        const bool has_storage = hasTimeStorage(d);
        if (has_storage) {
            const int order = systemInteger(*configs[i], "bdf_order", d.default_time_order);
            if (time_order != -1 && order != time_order)
                throw std::runtime_error("A transient group requires a common BDF order");
            time_order = order;
        }
        combined.fields.insert(combined.fields.end(), d.fields.begin(), d.fields.end());
        auto append_scales=[&](const std::string& vector_key,const std::string& scalar_key) {
            const auto values=configs[i]->execution.count(vector_key)?systemVector(*configs[i],vector_key):std::vector<double>(d.fields.size(),systemReal(*configs[i],scalar_key,1.));
            if(values.size()!=d.fields.size())throw std::runtime_error("Group member "+configs[i]->name+" has an invalid "+vector_key+" layout");
            auto& result=std::get<std::vector<double>>(config.execution.try_emplace(vector_key,std::vector<double>{}).first->second);
            result.insert(result.end(),values.begin(),values.end());
        };
        append_scales("residual_scales","residual_scale");
        if(scale_fields)append_scales("field_scales","field_scale");
        for (auto &c : d.contributions) {
            if (!c.diagnostic_group.empty())
                c.diagnostic_group = prefix + c.diagnostic_group;
            c.name = prefix + c.name;
            combined.contributions.push_back(std::move(c));
        }
        for (auto &c : d.local_contributions) {
            for (auto &m : c.materials)
                m.name = prefix + m.name;
            c.name = prefix + c.name;
            combined.local_contributions.push_back(std::move(c));
        }
        combined.stabilizations.insert(combined.stabilizations.end(),d.stabilizations.begin(),d.stabilizations.end());
        combined.essential.insert(combined.essential.end(), d.essential.begin(), d.essential.end());
        combined.zero_mean_fields.insert(combined.zero_mean_fields.end(),
                                         d.zero_mean_fields.begin(), d.zero_mean_fields.end());
        combined.saddle_blocks.insert(combined.saddle_blocks.end(), d.saddle_blocks.begin(),
                                      d.saddle_blocks.end());
        if (d.diagnostics) {
            auto fn = d.diagnostics;
            auto fields = d.fields;
            diagnostics.push_back([fn, fields, prefix](const FieldRegistry &registry) {
                auto values = fn(registry);
                std::map<std::string, double> scoped;
                for (const auto &v : values)
                    scoped.emplace(prefix + v.first, v.second);
                return scoped;
            });
        }
        if (systemBool(*configs[i], "check_tangent", false))
            config.execution["check_tangent"] = true;
    }
    if (time_order != -1)
        config.execution["bdf_order"] = double(time_order);
    if (has_lifecycle)
        combined.lifecycle = lifecycle;
    combined.checkpoint_state = [checkpoints] {
        auto tx = std::make_unique<StateTransaction>();
        for (const auto &p : checkpoints)
            tx->add(p.first, p.second());
        return tx;
    };
    if (!preparations.empty())
        combined.prepare_coefficients = [preparations](double t) {
            for (const auto &fn : preparations)
                fn(t);
        };
    if (!observers.empty())
        combined.observe_accepted = [observers](double t, const auto &f) {
            for (const auto &fn : observers)
                fn(t, f);
        };
    if (!value_observers.empty())
        combined.observe_values = [value_observers](double t, const auto &v) {
            for (const auto &fn : value_observers)
                fn(t, v);
        };
    combined.write_diagnostics = [writers](const auto &p) {
        for (const auto &fn : writers)
            fn(p);
    };
    combined.diagnostics = [diagnostics](const FieldRegistry &f) {
        std::map<std::string, double> result;
        for (const auto &fn : diagnostics) {
            auto values = fn(f);
            for (const auto &item : values)
                if (!result.emplace(item).second)
                    throw std::runtime_error("Duplicate group diagnostic: " + item.first);
        }
        return result;
    };
    return buildEquationSystem(config, std::move(combined), fields, runtime, transient);
}
} // namespace Nexus
