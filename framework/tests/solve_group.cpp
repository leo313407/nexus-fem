#include "nexus/discretization/assembly_result.hpp"
#include "nexus/config/case_fingerprint.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/material/scalar_material_trials.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/solver/solve_group.hpp"

#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {

// Independent roots x=2, y=1 at each degree of freedom. Both off-diagonal
// blocks contribute to the derivative, and the first x degree is prescribed.
class CoupledEquation final : public Nexus::GroupLinearization {
public:
    explicit CoupledEquation(int dofs) : dofs_(dofs), base_(2 * dofs), tangent_(2 * dofs) {}

    bool residual(const mfem::Vector& x, Nexus::EvaluationPoint point,
                  mfem::Vector& residual) override
    {
        if (point == Nexus::EvaluationPoint::NewtonBase) { base_ = x; }
        const auto* state = x.Read();
        auto* out = residual.Write();
        const int n = dofs_;
        mfem::forall(n, [=] MFEM_HOST_DEVICE (int i) {
            const double u = state[i];
            const double v = state[i + n];
            out[i] = u * u + 0.2 * v - 4.2;
            out[i + n] = v + 0.1 * u - 1.2;
        });
        return !reject_trials || point != Nexus::EvaluationPoint::Trial;
    }

    void analyticAction(const mfem::Vector& direction, mfem::Vector& value) const override
    {
        const auto* state = base_.Read();
        const auto* input = direction.Read();
        auto* out = value.Write();
        const int n = dofs_;
        mfem::forall(n, [=] MFEM_HOST_DEVICE (int i) {
            const double u = input[i];
            const double v = input[i + n];
            out[i] = 2.0 * state[i] * u + 0.2 * v;
            out[i + n] = v + 0.1 * u;
        });
    }

    const mfem::Operator& assembledTangent() override
    {
        const auto* state = base_.HostRead();
        tangent_ = 0.0;
        for (int i = 0; i < dofs_; ++i) {
            tangent_(i, i) = 2.0 * state[i];
            tangent_(i, i + dofs_) = 0.2;
            tangent_(i + dofs_, i) = 0.1;
            tangent_(i + dofs_, i + dofs_) = 1.0;
        }
        return tangent_;
    }

    mfem::Solver* refreshPreconditioner(const mfem::Array<int>&) override { return nullptr; }
    bool reject_trials = false;

private:
    int dofs_;
    mfem::Vector base_;
    mfem::DenseMatrix tangent_;
};

void assertTest(bool condition, const char* message)
{
    if (!condition) { throw std::runtime_error(message); }
}

} // namespace

int main(int argc, char** argv)
{
    Nexus::RuntimeContext runtime(argc, argv, "cpu");
    auto mesh = mfem::Mesh::MakeCartesian2D(1, 1, mfem::Element::QUADRILATERAL);
    Nexus::Field a({"a"}, mesh), b({"b"}, mesh);
    Nexus::AssemblyResult assembly({&a, &b});
    Nexus::SolveGroup group(assembly.layout(), runtime);
    const std::vector<Nexus::EquationDependency> dependencies{{"conductivity", "a", true, false}};
    assertTest(group.resolve(Nexus::GroupSolveMode::Auto, dependencies) ==
               Nexus::GroupSolveMode::Nonlinear, "automatic nonlinear dispatch");
    bool rejected_linear = false;
    try {
        group.resolve(Nexus::GroupSolveMode::Linear, dependencies);
    } catch (const std::runtime_error& error) {
        rejected_linear = std::string(error.what()).find("conductivity") != std::string::npos;
    }
    assertTest(rejected_linear, "explicit linear must diagnose the nonlinear equation term");
    assertTest(group.resolve(Nexus::GroupSolveMode::Auto, {{"conductivity", "a", true, true}}) ==
               Nexus::GroupSolveMode::Linear, "lagged coefficient permits the linear path");

    const int dofs = a.space().GetTrueVSize();
    CoupledEquation equation(dofs);
    Nexus::SolverConfig linear;
    linear.type = "gmres";
    linear.relative_tolerance = 1.0e-8;
    Nexus::NewtonOptions options;
    options.residual_scales = {2.0, 1.0};
    options.preconditioner_interval = 2;
    mfem::Array<int> essential({0});
    mfem::Vector state(2 * dofs), prescribed(2 * dofs);
    int analytic_iterations = 0;
    prescribed = 2.0;
    for(bool scaled:{false,true})for (auto strategy : {Nexus::TangentStrategy::Analytic, Nexus::TangentStrategy::Assembled,
                          Nexus::TangentStrategy::Difference}) {
        options.field_scales=scaled?std::vector<double>{10.,.2}:std::vector<double>{};
        options.tangent = strategy;
        state = 0.1;
        Nexus::SolveStatistics linear_stats;
        Nexus::NewtonStatistics newton_stats;
        assertTest(group.solveNewton(equation, essential, prescribed, linear, options,
                                     state, linear_stats, newton_stats), "Newton convergence");
        assertTest(state[0] == 2.0, "inhomogeneous constraint");
        for (int i = 0; i < dofs; ++i) {
            assertTest(std::abs(state[i] - 2.0) < 1.0e-8 &&
                       std::abs(state[i + dofs] - 1.0) < 1.0e-8, "independent coupled root");
        }
        assertTest(newton_stats.backtracks > 0 &&
                   newton_stats.preconditioner_updates == (newton_stats.iterations + 1) / 2,
                   "line search and independent preconditioner refresh");
        if (!scaled && strategy == Nexus::TangentStrategy::Analytic)
            analytic_iterations = newton_stats.iterations;
    }

    // The monitor uses the actual constrained, scaled nonlinear residual.
    // Its initial denominator is fixed for this solve, not a linear GMRES norm.
    options.field_scales.clear();
    options.tangent = Nexus::TangentStrategy::Analytic;
    options.print_level = 1;
    options.monitor_name = "qualified";
    state = 0.1;
    Nexus::SolveStatistics monitored_linear;
    Nexus::NewtonStatistics monitored_newton;
    std::ostringstream monitor;
    auto* original_output = std::cout.rdbuf(monitor.rdbuf());
    bool monitored_ok = false;
    try {
        monitored_ok = group.solveNewton(equation, essential, prescribed, linear,
                                         options, state, monitored_linear, monitored_newton);
    } catch (...) { std::cout.rdbuf(original_output); throw; }
    std::cout.rdbuf(original_output);
    assertTest(monitored_ok && monitored_newton.iterations == analytic_iterations,
               "monitor changed Newton iteration count");
    const auto text = monitor.str();
    const auto first = text.find("scaled_residual=");
    assertTest(first != std::string::npos, "missing nonlinear residual monitor");
    const double measured = std::stod(text.substr(first + std::string("scaled_residual=").size()));
    const double expected = std::sqrt((dofs-1)*std::pow(4.17/2.,2) + .9*.9 + (dofs-1)*1.09*1.09);
    assertTest(std::abs(measured/expected-1.) < 1e-13,
               "monitor did not exclude the constrained row or use residual scales");
    assertTest(text.find("normalized_residual_l2=1,") != std::string::npos &&
               text.find("converged=1") != std::string::npos,
               "monitor omitted initial normalization or final converged point");
    options.print_level = 0;

    options.tangent = Nexus::TangentStrategy::Analytic;
    options.max_backtracks = 1;
    state = 0.1;
    equation.reject_trials = true;
    Nexus::SolveStatistics linear_stats;
    Nexus::NewtonStatistics newton_stats;
    assertTest(!group.solveNewton(equation, essential, prescribed, linear, options,
                                  state, linear_stats, newton_stats),
               "rejected trial must fail collectively");
    assertTest(state.Min() == 0.1 && state.Max() == 0.1, "rejection changed the caller state");
    Nexus::ScalarMaterialTrials material;
    material.bind({{2.0, 1.0, 0.5, 0.0, 3.0}}, {0}, 2);
    mfem::Vector temperatures(2);
    temperatures = 1.0;
    assertTest(material.evaluate(Nexus::EvaluationPoint::Accepted, temperatures),
               "accepted affine property");
    temperatures = 2.0;
    assertTest(material.evaluate(Nexus::EvaluationPoint::NewtonBase, temperatures),
               "Newton base affine property");
    temperatures = 4.0;
    assertTest(!material.evaluate(Nexus::EvaluationPoint::Trial, temperatures),
               "out of range material trial");
    assertTest(material.data(Nexus::EvaluationPoint::Accepted).value.HostRead()[0] == 2.0 &&
               material.data(Nexus::EvaluationPoint::NewtonBase).value.HostRead()[0] == 2.5 &&
               material.data(Nexus::EvaluationPoint::NewtonBase).derivative.HostRead()[0] == 0.5,
               "invalid trial changed accepted values or Newton base");
    material.bind({{4.0, 1.0, 0.5, 0.0, 3.0}}, {0}, 2);
    bool stale_rejected = false;
    try { material.data(Nexus::EvaluationPoint::NewtonBase); }
    catch (const std::runtime_error&) { stale_rejected = true; }
    assertTest(stale_rejected, "structural material bind must invalidate old qdata");

    // P2 Eisenstat-Walker forcing term & fallback preconditioner refresh verification.
    {
        equation.reject_trials = false;
        Nexus::SolverConfig ew_linear;
        ew_linear.type = "gmres";
        ew_linear.relative_tolerance = 1.0e-10;
        Nexus::NewtonOptions ew_opts;
        ew_opts.residual_scales = {2.0, 1.0};
        ew_opts.relative_tolerance = 1.0e-11;
        ew_opts.forcing_term = Nexus::ForcingTermStrategy::EisenstatWalker;
        ew_opts.forcing_eta_initial = 0.2;
        ew_opts.forcing_eta_max = 0.8;
        ew_opts.forcing_gamma = 0.9;
        ew_opts.forcing_alpha = 2.0;
        mfem::Vector ew_state(2 * dofs);
        ew_state = 0.1;
        Nexus::SolveStatistics ew_lin_stats, const_lin_stats;
        Nexus::NewtonStatistics ew_newt_stats, const_newt_stats;
        assertTest(group.solveNewton(equation, essential, prescribed, ew_linear, ew_opts,
                                     ew_state, ew_lin_stats, ew_newt_stats),
                   "Eisenstat-Walker Newton convergence");
        assertTest(ew_newt_stats.inner.size() >= 2, "EW should take multiple inner iterations");
        assertTest(std::abs(ew_newt_stats.inner.front().linear_relative_tolerance - 0.2) < 1e-14,
                   "EW iteration 0 must use forcing_eta_initial");
        for (const auto& row : ew_newt_stats.inner) {
            assertTest(row.linear_relative_tolerance >= ew_linear.relative_tolerance - 1e-16 &&
                       row.linear_relative_tolerance <= ew_opts.forcing_eta_max + 1e-16,
                       "EW forcing tolerance must respect [eta_min, eta_max]");
        }
        Nexus::NewtonOptions const_opts = ew_opts;
        const_opts.forcing_term = Nexus::ForcingTermStrategy::Constant;
        mfem::Vector const_state(2 * dofs);
        const_state = 0.1;
        assertTest(group.solveNewton(equation, essential, prescribed, ew_linear, const_opts,
                                     const_state, const_lin_stats, const_newt_stats),
                   "Constant Newton convergence");
        for (int i = 0; i < 2 * dofs; ++i) {
            assertTest(std::abs(ew_state[i] - const_state[i]) < 1e-10,
                       "EW and constant Newton must converge to identical root");
        }
        assertTest(ew_lin_stats.iterations < const_lin_stats.iterations,
                   "EW should use fewer total linear iterations than constant 1e-10");

        // Invalid EW bounds must be rejected cleanly.
        Nexus::NewtonOptions bad_opts = ew_opts;
        bad_opts.forcing_eta_initial = 0.9;
        bad_opts.forcing_eta_max = 0.5;
        bool rejected_ew = false;
        try {
            group.solveNewton(equation, essential, prescribed, ew_linear, bad_opts,
                              const_state, const_lin_stats, const_newt_stats);
        } catch (const std::runtime_error&) {
            rejected_ew = true;
        }
        assertTest(rejected_ew, "eta_initial > eta_max must throw");

        // P2 fingerprint stability for defaults and sensitivity for non-default controls.
        Nexus::CaseConfig fp_case;
        fp_case.systems.emplace_back();
        fp_case.solve.groups.resize(1);
        fp_case.solve.groups[0].name = "coupled";
        const auto fp_default = Nexus::physicsFingerprint(fp_case);
        fp_case.solve.groups[0].newton.forcing_term = "constant";
        fp_case.solve.groups[0].newton.preconditioner_reuse_solves = 1;
        assertTest(Nexus::physicsFingerprint(fp_case) == fp_default,
                   "Explicit default P2 controls must preserve fingerprint");
        fp_case.solve.groups[0].newton.forcing_term = "eisenstat_walker";
        const auto fp_ew = Nexus::physicsFingerprint(fp_case);
        assertTest(fp_ew != fp_default, "EW forcing_term must update fingerprint");
        fp_case.solve.groups[0].newton.forcing_term = "constant";
        fp_case.solve.groups[0].newton.preconditioner_reuse_solves = 3;
        assertTest(Nexus::physicsFingerprint(fp_case) != fp_default &&
                   Nexus::physicsFingerprint(fp_case) != fp_ew,
                   "preconditioner_reuse_solves > 1 must update fingerprint");
    }
    std::cout << "Analytic, assembled, and difference tangent checks passed\n";
}
