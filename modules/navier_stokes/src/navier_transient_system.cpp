#include <sstream>
#include <tuple>
#include "nexus/navier_stokes/navier_transient_system.hpp"
#include "nexus/boundary/boundary_marker.hpp"
#include "nexus/config/system_settings.hpp"
#include "nexus/solver/pressure_solver_service.hpp"

#include "nexus/navier_stokes/free_slip_boundary_condition.hpp"
#include "nexus/navier_stokes/mfem/navier_solver.hpp"

#include <chrono>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <stdexcept>

namespace Nexus {
namespace {

class MmsVelocity final : public mfem::VectorCoefficient {
public:
    explicit MmsVelocity(int dimension) : mfem::VectorCoefficient(dimension) {}
    void Eval(mfem::Vector& u, mfem::ElementTransformation& transformation,
              const mfem::IntegrationPoint& point) override
    {
        mfem::Vector x;
        transformation.Transform(point, x);
        const double t = GetTime();
        u.SetSize(vdim);
        u[0] = M_PI * std::sin(t) * std::pow(std::sin(M_PI * x[0]), 2.0) * std::sin(2.0 * M_PI * x[1]);
        u[1] = -M_PI * std::sin(t) * std::sin(2.0 * M_PI * x[0]) * std::pow(std::sin(M_PI * x[1]), 2.0);
    }
};

class MmsPressure final : public mfem::Coefficient {
public:
    double Eval(mfem::ElementTransformation& transformation,
                const mfem::IntegrationPoint& point) override
    {
        mfem::Vector x;
        transformation.Transform(point, x);
        return std::cos(M_PI * x[0]) * std::sin(GetTime()) * std::sin(M_PI * x[1]);
    }
};

class MmsAcceleration final : public mfem::VectorCoefficient {
public:
    MmsAcceleration(int dimension, double viscosity)
        : mfem::VectorCoefficient(dimension), viscosity_(viscosity) {}
    void Eval(mfem::Vector& u, mfem::ElementTransformation& transformation,
              const mfem::IntegrationPoint& point) override
    {
        mfem::Vector x;
        transformation.Transform(point, x);
        const double xi = x[0], yi = x[1], t = GetTime();
        u.SetSize(vdim);
        u[0] = M_PI * std::sin(t) * std::sin(M_PI * xi) * std::sin(M_PI * yi)
               * (-1.0 + 2.0 * M_PI * M_PI * std::sin(t) * std::sin(M_PI * xi)
                  * std::sin(2.0 * M_PI * xi) * std::sin(M_PI * yi))
               + M_PI * (2.0 * viscosity_ * M_PI * M_PI
                  * (1.0 - 2.0 * std::cos(2.0 * M_PI * xi)) * std::sin(t)
                  + std::cos(t) * std::pow(std::sin(M_PI * xi), 2.0))
                  * std::sin(2.0 * M_PI * yi);
        u[1] = M_PI * std::cos(M_PI * yi) * std::sin(t)
               * (std::cos(M_PI * xi) + 2.0 * viscosity_ * M_PI * M_PI
                  * std::cos(M_PI * yi) * std::sin(2.0 * M_PI * xi))
               - M_PI * (std::cos(t) + 6.0 * viscosity_ * M_PI * M_PI * std::sin(t))
                  * std::sin(2.0 * M_PI * xi) * std::pow(std::sin(M_PI * yi), 2.0)
               + 4.0 * std::pow(M_PI, 3.0) * std::cos(M_PI * yi) * std::pow(std::sin(t), 2.0)
                  * std::pow(std::sin(M_PI * xi), 2.0) * std::pow(std::sin(M_PI * yi), 3.0);
    }
private:
    double viscosity_;
};

class CoupledBuoyancy final : public mfem::VectorCoefficient {
public:
    CoupledBuoyancy(int dimension, mfem::GridFunction& temperature, double strength,
                    double reference)
        : mfem::VectorCoefficient(dimension), temperature_(temperature), strength_(strength),
          reference_(reference) {}
    void Eval(mfem::Vector& value, mfem::ElementTransformation& transformation,
              const mfem::IntegrationPoint& point) override
    {
        value.SetSize(vdim);
        double* host_value = value.HostWrite();
        std::fill(host_value, host_value + vdim, 0.0);
        host_value[vdim - 1] = strength_ *
            (temperature_.GetValue(transformation.ElementNo, point) - reference_);
    }
    void Project(mfem::QuadratureFunction& values) override
    {
        MFEM_VERIFY(values.GetVDim() == vdim,
                    "Buoyancy quadrature data has the wrong vector dimension");
        mfem::QuadratureFunction temperature_values(values.GetSpace());
        temperature_values.ProjectGridFunction(temperature_);
        MFEM_VERIFY(temperature_values.GetVDim() == 1,
                    "Buoyancy temperature must be a scalar field");
        const int points = temperature_values.Size();
        const int dimension = vdim;
        const double strength = strength_;
        const double reference = reference_;
        const double* temperature = temperature_values.Read();
        double* output = values.Write();
        mfem::forall(points, [=] MFEM_HOST_DEVICE(int point) {
            for (int component = 0; component < dimension; ++component) {
                output[dimension * point + component] = 0.0;
            }
            output[dimension * point + dimension - 1] =
                strength * (temperature[point] - reference);
        });
    }
private:
    mfem::GridFunction& temperature_;
    double strength_;
    double reference_;
};

mfem::Array<int> allAttributes(int maximum)
{
    mfem::Array<int> marker(maximum);
    marker = 1;
    return marker;
}

void readGridFunction(const std::filesystem::path& path, mfem::GridFunction& target)
{
    std::ifstream input(path);
    if (!input) { throw std::runtime_error("Cannot read checkpoint field: " + path.string()); }
    mfem::GridFunction loaded(target.FESpace()->GetMesh(), input);
    if (loaded.Size() != target.Size()) { throw std::runtime_error("Checkpoint field size mismatch: " + path.string()); }
    target = loaded;
}

} // namespace

NavierTransientSystem::NavierTransientSystem(SystemConfig config, FieldRegistry& fields,
                                             RuntimeContext& runtime, CouplingGraph& coupling)
    : config_(std::move(config)), runtime_(runtime), coupling_(coupling),
      velocity_(fields.get(config_.equation.fields.at(0))), pressure_(fields.get(config_.equation.fields.at(1))),
      exact_solution_(systemString(config_, "exact_solution")),
      viscosity_(systemReal(config_, "viscosity", 1.0)),
      partial_assembly_(systemBool(config_, "partial_assembly", true)),
      numerical_integration_(systemBool(config_, "numerical_integration", false)),
      bdf_order_(systemInteger(config_, "bdf_order", 1)),
      max_cfl_(systemReal(config_, "max_cfl", 1.0e30)),
      heat_source_system_(systemString(config_, "heat_source_system")),
      coupling_strength_(systemReal(config_, "coupling_strength", 1.0)),
      buoyancy_reference_temperature_(systemReal(
          config_, "buoyancy_reference_temperature", 0.0))
{
    validate();
    auto* mesh = dynamic_cast<mfem::ParMesh*>(velocity_.space().GetMesh());
    mesh->EnsureNodes();
    if (mesh->GetNodes()) { mesh->GetNodes()->HostRead(); }
    solver_ = std::make_unique<mfem::navier::NavierSolver>(
        mesh, velocity_.descriptor().order, viscosity_);
    solver_->EnablePA(partial_assembly_);
    solver_->EnableNI(numerical_integration_);
    solver_->EnableDebug(std::getenv("NEXUS_NAVIER_DEBUG") != nullptr);
    solver_->SetMaxBDFOrder(bdf_order_);
    solver_->SetMassSolverParameters(config_.solver.mass_relative_tolerance,
                                     config_.solver.max_iterations, config_.solver.print_level);
    solver_->SetPressureSolverParameters(config_.solver.pressure_relative_tolerance,
                                         config_.solver.max_iterations, config_.solver.print_level);
    solver_->SetHelmholtzSolverParameters(config_.solver.helmholtz_relative_tolerance,
                                          config_.solver.max_iterations, config_.solver.print_level);

    if (exact_solution_ == "navier_mms") {
        auto* initial = new MmsVelocity(mesh->Dimension());
        initial->SetTime(0.0);
        solver_->GetCurrentVelocity()->ProjectCoefficient(*initial);
        delete initial;
        auto boundary = allAttributes(mesh->bdr_attributes.Max());
        solver_->AddVelDirichletBC(new MmsVelocity(mesh->Dimension()), boundary);
        auto domain = allAttributes(mesh->attributes.Max());
        solver_->AddAccelTerm(new MmsAcceleration(mesh->Dimension(), viscosity_), domain);
    } else {
        for (const auto& bc : config_.equation.boundary_conditions) {
            if (bc.type == "velocity_dirichlet") {
                auto marker = boundaryMarker(*mesh, bc.attributes);
                mfem::Vector value(mesh->Dimension());
                value = 0.0;
                for (int d = 0; d < value.Size() &&
                                d < static_cast<int>(bc.vector_value.size()); ++d) {
                    value[d] = bc.vector_value[static_cast<std::size_t>(d)];
                }
                solver_->AddVelDirichletBC(
                    new mfem::VectorConstantCoefficient(value), marker);
            } else if (bc.type == "free_slip") {
                FreeSlipBoundaryCondition(bc).apply(*solver_, *mesh);
            } else {
                throw std::runtime_error("Unsupported Navier boundary condition: " + bc.type);
            }
        }
    }
    velocity_.bindExternal(*solver_->GetCurrentVelocity(), field_owner_token_);
    pressure_.bindExternal(*solver_->GetCurrentPressure(), field_owner_token_);
    assembly_ = partial_assembly_ ? "partial" : "full";
    preconditioner_ = partial_assembly_
        ? "mass_jacobi+pressure_lor_amg_batched_device+helmholtz_jacobi"
        : "mass_jacobi+pressure_amg+helmholtz_jacobi";
}

NavierTransientSystem::~NavierTransientSystem() = default;

void NavierTransientSystem::validate() const
{
    if (config_.equation.fields.size() != 2) { throw std::runtime_error("Navier system requires velocity and pressure fields"); }
    if (!velocity_.isParallel() || !pressure_.isParallel()) {
        throw std::runtime_error("Navier system requires ParMesh fields");
    }
    if (velocity_.descriptor().family != "H1" || pressure_.descriptor().family != "H1" ||
        velocity_.descriptor().components != velocity_.space().GetMesh()->Dimension() ||
        pressure_.descriptor().components != 1 ||
        velocity_.descriptor().order != pressure_.descriptor().order ||
        velocity_.space().GetMesh() != pressure_.space().GetMesh()) {
        throw std::runtime_error("Navier requires equal-order vector H1 velocity and scalar H1 pressure on one mesh");
    }
    if (viscosity_ <= 0.0 || bdf_order_ < 1 || bdf_order_ > 3 || max_cfl_ <= 0.0) {
        throw std::runtime_error("Navier viscosity/BDF order is invalid");
    }
    if (!std::isfinite(buoyancy_reference_temperature_)) {
        throw std::runtime_error("Navier buoyancy reference temperature is invalid");
    }
}

std::unique_ptr<StateSnapshot> NavierTransientSystem::checkpointState() {
    std::ostringstream stream;stream<<std::setprecision(17);solver_->SaveHistory(stream);const auto history=stream.str();
    auto saved=std::make_tuple(accepted_pressure_,velocity_l2_error_,pressure_l2_error_,divergence_l2_,net_boundary_mass_flux_,kinetic_energy_,cfl_,velocity_mass_solver_iterations_,pressure_iterations_,helmholtz_iterations_,mass_residual_,pressure_residual_,helmholtz_residual_,buoyancy_temperature_min_,buoyancy_temperature_max_,hypre_policy_restored_);
    return stateSnapshot([this,history,saved]{std::istringstream input(history);solver_->LoadHistory(input);std::tie(accepted_pressure_,velocity_l2_error_,pressure_l2_error_,divergence_l2_,net_boundary_mass_flux_,kinetic_energy_,cfl_,velocity_mass_solver_iterations_,pressure_iterations_,helmholtz_iterations_,mass_residual_,pressure_residual_,helmholtz_residual_,buoyancy_temperature_min_,buoyancy_temperature_max_,hypre_policy_restored_)=saved;
        velocity_.bindTrialView(*solver_->GetCurrentVelocity(),field_owner_token_);pressure_.bindTrialView(*solver_->GetCurrentPressure(),field_owner_token_);
    });
}
void NavierTransientSystem::setupTime(const TimeState& state)
{
    if (!setup_) {
        if (!heat_source_system_.empty()) {
            auto& temperature = coupling_.buffer(heat_source_system_, config_.name,
                                                  "buoyancy_temperature");
            buoyancy_temperature_ = &temperature;
            auto* mesh = velocity_.parSpace().GetParMesh();
            auto domain = allAttributes(mesh->attributes.Max());
            solver_->AddAccelTerm(new CoupledBuoyancy(mesh->Dimension(), temperature,
                                                       coupling_strength_,
                                                       buoyancy_reference_temperature_), domain);
        }
        solver_->Setup(state.dt);
        setup_ = true;
    }
}

bool NavierTransientSystem::beginStep(const TimeState&)
{
    accepted_pressure_ = *solver_->GetCurrentPressure();
    velocity_.bindTrialView(*solver_->GetCurrentVelocity(), field_owner_token_);
    return true;
}

bool NavierTransientSystem::advanceStep(TimeState& state)
{
    HyprePolicyGuard policy_guard("navier pressure solve");
    const auto start = std::chrono::steady_clock::now();
    if (buoyancy_temperature_) {
        if (!partial_assembly_) { buoyancy_temperature_->HostRead(); }
        buoyancy_temperature_min_ = runtime_.min(buoyancy_temperature_->Min());
        buoyancy_temperature_max_ = runtime_.max(buoyancy_temperature_->Max());
    }
    double local_time = state.time;
    solver_->Step(local_time, state.dt, state.step, true);
    hypre_policy_restored_ = policy_guard.unchanged();
    policy_guard.verify();
    statistics_.solve_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    velocity_.bindTrialView(*solver_->GetProvisionalVelocity(), field_owner_token_);
    updateStepDiagnostics(state.dt);
    statistics_.calls++;
    statistics_.iterations += velocity_mass_solver_iterations_ + pressure_iterations_ + helmholtz_iterations_;
    statistics_.final_norm = std::max({mass_residual_, pressure_residual_, helmholtz_residual_});
    statistics_.converged = solver_->MassConverged() && solver_->PressureConverged() &&
                            solver_->HelmholtzConverged() && std::isfinite(cfl_) &&
                            cfl_ <= max_cfl_;
    return statistics_.converged;
}

void NavierTransientSystem::acceptStep(const TimeState& state)
{
    solver_->UpdateTimestepHistory(state.dt);
    velocity_.bindTrialView(*solver_->GetCurrentVelocity(), field_owner_token_);
    updateAcceptedErrors(state.time);
    updateAcceptedFlowDiagnostics();
}

void NavierTransientSystem::rejectStep(const TimeState&)
{
    if (accepted_pressure_.Size() == solver_->GetCurrentPressure()->Size()) {
        *solver_->GetCurrentPressure() = accepted_pressure_;
    }
    velocity_.bindTrialView(*solver_->GetCurrentVelocity(), field_owner_token_);
    pressure_.bindTrialView(*solver_->GetCurrentPressure(), field_owner_token_);
}

void NavierTransientSystem::updateStepDiagnostics(double dt)
{
    velocity_mass_solver_iterations_ = solver_->GetMassIterations();
    pressure_iterations_ = solver_->GetPressureIterations();
    helmholtz_iterations_ = solver_->GetHelmholtzIterations();
    mass_residual_ = solver_->GetMassFinalNorm();
    pressure_residual_ = solver_->GetPressureFinalNorm();
    helmholtz_residual_ = solver_->GetHelmholtzFinalNorm();
    cfl_ = solver_->ComputeCFL(*solver_->GetProvisionalVelocity(), dt);
}

void NavierTransientSystem::updateAcceptedErrors(double time)
{
    if (exact_solution_ == "navier_mms") {
        MmsVelocity exact_velocity(velocity_.space().GetMesh()->Dimension());
        MmsPressure exact_pressure;
        exact_velocity.SetTime(time);
        exact_pressure.SetTime(time);
        velocity_l2_error_ = solver_->GetCurrentVelocity()->ComputeL2Error(exact_velocity);
        pressure_l2_error_ = solver_->GetCurrentPressure()->ComputeL2Error(exact_pressure);
    }
}

void NavierTransientSystem::updateAcceptedFlowDiagnostics()
{
    const auto& velocity = *solver_->GetCurrentVelocity();
    const auto& space = *velocity.ParFESpace();
    auto& mesh = *space.GetParMesh();
    double local_divergence_squared = 0.0;
    double local_kinetic_energy = 0.0;
    mfem::Vector value(mesh.SpaceDimension());

    for (int element = 0; element < space.GetNE(); ++element) {
        const auto& finite_element = *space.GetFE(element);
        const int integration_order = 2 * finite_element.GetOrder() + 2;
        const auto& rule = mfem::IntRules.Get(finite_element.GetGeomType(), integration_order);
        auto* transformation = space.GetElementTransformation(element);
        for (int point_index = 0; point_index < rule.GetNPoints(); ++point_index) {
            const auto& point = rule.IntPoint(point_index);
            transformation->SetIntPoint(&point);
            const double weight = point.weight * transformation->Weight();
            const double divergence = velocity.GetDivergence(*transformation);
            velocity.GetVectorValue(*transformation, point, value);
            local_divergence_squared += weight * divergence * divergence;
            local_kinetic_energy += 0.5 * weight * (value * value);
        }
    }

    double local_boundary_flux = 0.0;
    mfem::Vector normal(mesh.SpaceDimension());
    mfem::IntegrationPoint element_point;
    for (int boundary_element = 0; boundary_element < mesh.GetNBE(); ++boundary_element) {
        auto* face = mesh.GetBdrFaceTransformations(boundary_element);
        if (!face) { continue; }
        const auto& finite_element = *space.GetFE(face->Elem1No);
        const int integration_order = 2 * finite_element.GetOrder() + 2;
        const auto& rule = mfem::IntRules.Get(face->FaceGeom, integration_order);
        for (int point_index = 0; point_index < rule.GetNPoints(); ++point_index) {
            const auto& point = rule.IntPoint(point_index);
            face->Loc1.Transform(point, element_point);
            face->Face->SetIntPoint(&point);
            mfem::CalcOrtho(face->Face->Jacobian(), normal);
            velocity.GetVectorValue(*face->Elem1, element_point, value);
            local_boundary_flux += point.weight * (value * normal);
        }
    }

    divergence_l2_ = std::sqrt(std::max(0.0, runtime_.sum(local_divergence_squared)));
    net_boundary_mass_flux_ = runtime_.sum(local_boundary_flux);
    kinetic_energy_ = runtime_.sum(local_kinetic_energy);
}

std::map<std::string, double> NavierTransientSystem::diagnostics() const
{
    auto result = PressureSolverService::metrics(
        {"navier", "projection_pressure_poisson", false,
         partial_assembly_, true}, hypre_policy_restored_);
    result.insert({{"cfl", cfl_}, {"max_cfl", max_cfl_},
            {"velocity_l2_error", velocity_l2_error_},
            {"pressure_l2_error", pressure_l2_error_},
            {"bdf_order", static_cast<double>(bdf_order_)},
            {"divergence_l2", divergence_l2_},
            {"net_boundary_mass_flux", net_boundary_mass_flux_},
            {"kinetic_energy", kinetic_energy_},
            {"velocity_mass_solver_iterations", velocity_mass_solver_iterations_},
            {"mass_iterations", velocity_mass_solver_iterations_},
            {"mass_iterations_deprecated", 1.0},
            {"pressure_iterations", pressure_iterations_}, {"helmholtz_iterations", helmholtz_iterations_},
            {"mass_residual", mass_residual_}, {"pressure_residual", pressure_residual_},
            {"helmholtz_residual", helmholtz_residual_},
            {"buoyancy_temperature_min", buoyancy_temperature_min_},
            {"buoyancy_temperature_max", buoyancy_temperature_max_},
            {"pressure_lor", partial_assembly_ ? 1.0 : 0.0},
            {"navier_projection_pressure_poisson", 1.0},
            {"hypre_policy_restored", hypre_policy_restored_ ? 1.0 : 0.0}});
    return result;
}

void NavierTransientSystem::saveState(const std::filesystem::path& directory) const
{
    std::ofstream velocity_file(directory / "velocity.gf");
    std::ofstream pressure_file(directory / "pressure.gf");
    velocity_file.precision(17);
    pressure_file.precision(17);
    solver_->GetCurrentVelocity()->Save(velocity_file);
    solver_->GetCurrentPressure()->Save(pressure_file);
    std::ofstream history(directory / "history.txt");
    history.precision(17);
    solver_->SaveHistory(history);
    std::ofstream metadata(directory / "state.meta");
    metadata << "NEXUS_NAVIER_STATE_V1\n" << bdf_order_ << ' '
             << velocity_.solution().Size() << ' ' << pressure_.solution().Size() << '\n';
}

void NavierTransientSystem::loadState(const std::filesystem::path& directory, const TimeState& state)
{
    readGridFunction(directory / "velocity.gf", *solver_->GetCurrentVelocity());
    readGridFunction(directory / "pressure.gf", *solver_->GetCurrentPressure());
    std::ifstream metadata(directory / "state.meta");
    std::string version;
    int bdf_order = 0, velocity_size = 0, pressure_size = 0;
    metadata >> version >> bdf_order >> velocity_size >> pressure_size;
    if (version != "NEXUS_NAVIER_STATE_V1" || bdf_order != bdf_order_ ||
        velocity_size != velocity_.solution().Size() || pressure_size != pressure_.solution().Size()) {
        throw std::runtime_error("Incompatible Navier checkpoint metadata");
    }
    std::ifstream history(directory / "history.txt");
    if (!history) { throw std::runtime_error("Cannot read Navier checkpoint history"); }
    solver_->LoadHistory(history);
    velocity_.bindExternal(*solver_->GetCurrentVelocity(), field_owner_token_);
    pressure_.bindExternal(*solver_->GetCurrentPressure(), field_owner_token_);
}

} // namespace Nexus
