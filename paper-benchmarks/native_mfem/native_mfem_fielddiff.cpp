#include "mfem.hpp"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>

using namespace mfem;

namespace {
double exactTemp(const Vector &x) { return 1.0 + 0.25 * std::sin(M_PI * x[0]) * std::sin(M_PI * x[1]); }
double sourceRhs(const Vector &x) {
    const double sx = std::sin(M_PI * x[0]), cx = std::cos(M_PI * x[0]);
    const double sy = std::sin(M_PI * x[1]), cy = std::cos(M_PI * x[1]);
    return 0.5 * M_PI * M_PI * (1.0 + 0.05 * sx * sy) * sx * sy
         - 0.2 * 0.0625 * M_PI * M_PI * (cx * cx * sy * sy + sx * sx * cy * cy);
}

class IntervalBoomerAMG final : public Solver {
public:
    IntervalBoomerAMG(ParFiniteElementSpace &fes, Coefficient &k_coeff,
                      const IntegrationRule &ir, const Array<int> &ess_tdofs, int interval)
        : Solver(fes.GetTrueVSize()), fes_(fes), k_coeff_(k_coeff), ir_(ir),
          ess_tdofs_(ess_tdofs), interval_(interval) {}

    void SetOperator(const Operator &) override {
        if (calls_++ % interval_ != 0) return;
        amg_.reset();
        pmat_.Clear();
        pform_ = std::make_unique<ParBilinearForm>(&fes_);
        pform_->AddDomainIntegrator(new DiffusionIntegrator(k_coeff_, &ir_));
        pform_->Assemble();
        pform_->Finalize();
        pform_->FormSystemMatrix(ess_tdofs_, pmat_);
        amg_ = std::make_unique<HypreBoomerAMG>(*pmat_.As<HypreParMatrix>());
        amg_->SetCoarsening(8);
        amg_->SetAggressiveCoarsening(0);
        amg_->SetInterpolation(6);
        amg_->SetStrengthThresh(0.25);
        amg_->SetRelaxType(18);
        amg_->SetCycleNumSweeps(1, 1);
        amg_->SetCycleType(1);
        amg_->SetMaxLevels(25);
        amg_->SetMaxIter(1);
        amg_->SetTol(0.0);
        HYPRE_Solver h = *amg_;
        HYPRE_BoomerAMGSetPMaxElmts(h, 4);
        HYPRE_BoomerAMGSetCycleRelaxType(h, 9, 3);
        amg_->SetPrintLevel(0);
        amg_->iterative_mode = false;
    }

    void Mult(const Vector &b, Vector &x) const override { amg_->Mult(b, x); }

private:
    ParFiniteElementSpace &fes_;
    Coefficient &k_coeff_;
    const IntegrationRule &ir_;
    const Array<int> &ess_tdofs_;
    int interval_, calls_ = 0;
    std::unique_ptr<ParBilinearForm> pform_;
    OperatorHandle pmat_;
    std::unique_ptr<HypreBoomerAMG> amg_;
};

class NonlinearHeatOperator final : public Operator {
public:
    NonlinearHeatOperator(ParFiniteElementSpace &fes, const Vector &rhs,
                          const Array<int> &ess_tdofs, const IntegrationRule &ir)
        : Operator(fes.GetTrueVSize()), fes_(fes), rhs_(rhs), ess_tdofs_(ess_tdofs), ir_(ir),
          qs_(*fes.GetMesh(), ir), k_qf_(&qs_, 1), b_qf_(&qs_, 2),
          k_coeff_(k_qf_), b_coeff_(b_qf_),
          res_form_(&fes_), jac_form_(&fes_),
          loc_(fes.GetVSize()), evec_(fes.GetNE() * fes.GetTypicalFE()->GetDof()) {
        loc_.UseDevice(true);
        evec_.UseDevice(true);
        tq_.SetSize(qs_.GetNE() * ir.GetNPoints());
        tq_.UseDevice(true);
        res_form_.SetAssemblyLevel(AssemblyLevel::PARTIAL);
        res_form_.AddDomainIntegrator(new DiffusionIntegrator(k_coeff_, &ir_));
        jac_form_.SetAssemblyLevel(AssemblyLevel::PARTIAL);
        jac_form_.AddDomainIntegrator(new DiffusionIntegrator(k_coeff_, &ir_));
        auto *conv = new ConvectionIntegrator(b_coeff_);
        conv->SetIntRule(&ir_);
        auto *tconv = new TransposeIntegrator(conv);
        tconv->SetIntRule(&ir_);
        jac_form_.AddDomainIntegrator(tconv);
    }

    void updateQuadState(const Vector &x) const {
        if (const auto *P = fes_.GetProlongationMatrix()) {
            P->Mult(x, loc_);
            fes_.GetElementRestriction(ElementDofOrdering::LEXICOGRAPHIC)->Mult(loc_, evec_);
        } else {
            fes_.GetElementRestriction(ElementDofOrdering::LEXICOGRAPHIC)->Mult(x, evec_);
        }
        const auto *qi = fes_.GetQuadratureInterpolator(ir_);
        qi->SetOutputLayout(QVectorLayout::byVDIM);
        qi->Values(evec_, tq_);
        qi->PhysDerivatives(evec_, b_qf_);
        const int nq_tot = tq_.Size();
        const real_t *t_ptr = tq_.Read();
        real_t *k_ptr = k_qf_.Write();
        real_t *b_ptr = b_qf_.ReadWrite();
        mfem::forall(nq_tot, [=] MFEM_HOST_DEVICE (int i) {
            k_ptr[i] = 1.0 + 0.2 * (t_ptr[i] - 1.0);
            b_ptr[2 * i] *= 0.2;
            b_ptr[2 * i + 1] *= 0.2;
        });
    }

    void Mult(const Vector &x, Vector &y) const override {
        updateQuadState(x);
        res_form_.Assemble();
        res_form_.Mult(x, y);
        y -= rhs_;
        y.SetSubVector(ess_tdofs_, 0.0);
    }

    Operator &GetGradient(const Vector &x) const override {
        updateQuadState(x);
        jac_form_.Assemble();
        jac_op_.Clear();
        jac_form_.FormSystemMatrix(ess_tdofs_, jac_op_);
        return *jac_op_;
    }

    Coefficient &conductivity() { return k_coeff_; }
    MemoryClass GetMemoryClass() const override { return Device::GetMemoryClass(); }

private:
    ParFiniteElementSpace &fes_;
    const Vector &rhs_;
    const Array<int> &ess_tdofs_;
    const IntegrationRule &ir_;
    QuadratureSpace qs_;
    mutable QuadratureFunction k_qf_, b_qf_;
    QuadratureFunctionCoefficient k_coeff_;
    VectorQuadratureFunctionCoefficient b_coeff_;
    mutable ParBilinearForm res_form_, jac_form_;
    mutable OperatorHandle jac_op_;
    mutable Vector loc_, evec_, tq_;
};
} // namespace

int main(int argc, char **argv) {
    Mpi::Init(argc, argv);
    const char *dev_arg = "cpu", *nexus_mesh_arg = "", *nexus_gf_arg = "";
    int order = 1, n = 100;
    OptionsParser args(argc, argv);
    args.AddOption(&dev_arg, "--device", "--device", "Backend device: cpu or cuda.");
    args.AddOption(&order, "-p", "--order", "Polynomial order.");
    args.AddOption(&n, "-n", "--n", "Mesh subdivisions per side.");
    args.AddOption(&nexus_mesh_arg, "--nexus-mesh", "--nexus-mesh", "Saved NEXUS mesh path.");
    args.AddOption(&nexus_gf_arg, "--nexus-gf", "--nexus-gf", "Saved NEXUS GridFunction path.");
    args.ParseCheck();

    Device device(dev_arg);
    Hypre::Init();

    // Load exact NEXUS saved mesh so element/DOF numbering matches identically (or compare via GridFunctionCoefficient)
    Mesh serial_mesh(nexus_mesh_arg, 1, 1);
    ParMesh pmesh(MPI_COMM_WORLD, serial_mesh);
    serial_mesh.Clear();

    H1_FECollection fec(order, 2);
    ParFiniteElementSpace fes(&pmesh, &fec);
    Array<int> ess_bdr(pmesh.bdr_attributes.Max()), ess_tdofs;
    ess_bdr = 1;
    fes.GetEssentialTrueDofs(ess_bdr, ess_tdofs);

    ParGridFunction T(&fes);
    T = 1.1;
    ConstantCoefficient one(1.0);
    T.ProjectBdrCoefficient(one, ess_bdr);
    Vector x(fes.GetTrueVSize());
    T.GetTrueDofs(x);

    const IntegrationRule &ir8 = IntRules.Get(Geometry::SQUARE, 8);
    FunctionCoefficient f_coeff(sourceRhs);
    ParLinearForm b_form(&fes);
    b_form.AddDomainIntegrator(new DomainLFIntegrator(f_coeff));
    b_form.Assemble();
    std::unique_ptr<HypreParVector> rhs(b_form.ParallelAssemble());

    NonlinearHeatOperator oper(fes, *rhs, ess_tdofs, ir8);
    IntervalBoomerAMG amg(fes, oper.conductivity(), ir8, ess_tdofs, 2);

    GMRESSolver gmres(MPI_COMM_WORLD);
    gmres.SetKDim(50);
    gmres.SetRelTol(1e-12);
    gmres.SetAbsTol(2.0e-14);
    gmres.SetMaxIter(10000);
    gmres.SetPrintLevel(0);
    gmres.SetPreconditioner(amg);
    gmres.iterative_mode = false;

    NewtonSolver newton(MPI_COMM_WORLD);
    newton.SetOperator(oper);
    newton.SetSolver(gmres);
    newton.SetRelTol(1e-11);
    newton.SetAbsTol(2.0e-13);
    newton.SetMaxIter(60);
    newton.SetPrintLevel(0);
    newton.iterative_mode = true;

    Vector zero_rhs;
    newton.Mult(zero_rhs, x);
    T.SetFromTrueDofs(x);

    // Load saved NEXUS solution on the exact same mesh & space
    std::ifstream gfs(nexus_gf_arg);
    GridFunction T_nexus(&pmesh, gfs);

    FunctionCoefficient exact_coeff(exactTemp);
    GridFunctionCoefficient nexus_coeff(&T_nexus);
    const IntegrationRule *irs10[Geometry::NumGeom] = {};
    irs10[Geometry::SQUARE] = &IntRules.Get(Geometry::SQUARE, 10);

    const double l2_err_native = T.ComputeL2Error(exact_coeff, irs10);
    const double l2_err_nexus = T_nexus.ComputeL2Error(exact_coeff, irs10);
    const double l2_field_diff = T.ComputeL2Error(nexus_coeff, irs10);

    Vector diff_vec(T.Size());
    const double *a = T.HostRead();
    const double *b = T_nexus.HostRead();
    double max_nodal = 0.0;
    for (int i = 0; i < T.Size(); ++i) {
        max_nodal = std::max(max_nodal, std::abs(a[i] - b[i]));
    }

    std::cout << std::setprecision(16)
              << "{\"order\":" << order << ",\"n\":" << n << ",\"device\":\"" << dev_arg << "\""
              << ",\"dofs\":" << fes.GlobalTrueVSize()
              << ",\"converged\":" << (newton.GetConverged() ? "true" : "false")
              << ",\"l2_err_native\":" << l2_err_native
              << ",\"l2_err_nexus\":" << l2_err_nexus
              << ",\"abs_delta_l2_err\":" << std::abs(l2_err_native - l2_err_nexus)
              << ",\"direct_l2_field_diff\":" << l2_field_diff
              << ",\"max_nodal_diff\":" << max_nodal
              << "}\n";
    return newton.GetConverged() ? 0 : 2;
}
