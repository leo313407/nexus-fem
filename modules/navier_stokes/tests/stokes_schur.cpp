#include "nexus/solver/pressure_solver_service.hpp"
#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Spectrum {
    double minimum;
    double maximum;
    double condition;
    double optimal_scale;
};

double analyticPressure(const mfem::Vector& x)
{
    return std::sin(M_PI * x[0]) * std::cos(M_PI * x[1]);
}

void analyticVelocity(const mfem::Vector& x, mfem::Vector& value)
{
    value[0] = std::sin(M_PI * x[0]) * std::sin(M_PI * x[1]);
    value[1] = std::sin(2.0 * M_PI * x[0]) * std::sin(M_PI * x[1]);
}

double dot(const mfem::Vector& x, const mfem::Vector& y)
{
    double value = 0.0;
    for (int i = 0; i < x.Size(); ++i) { value += x[i] * y[i]; }
    return value;
}

double rayleigh(const mfem::DenseMatrix& numerator,
                const mfem::DenseMatrix& denominator,
                const mfem::Vector& x)
{
    mfem::Vector ax(x.Size()), bx(x.Size());
    numerator.Mult(x, ax);
    denominator.Mult(x, bx);
    return dot(x, ax) / dot(x, bx);
}

double largestGeneralizedEigenvalue(const mfem::DenseMatrix& numerator,
                                    const mfem::DenseMatrix& denominator,
                                    int seed)
{
    mfem::DenseMatrix denominator_copy(denominator);
    mfem::DenseMatrixInverse inverse(denominator_copy, true);
    mfem::Vector x(numerator.Width()), ax(numerator.Height()), next(numerator.Height());
    for (int i = 0; i < x.Size(); ++i) {
        x[i] = std::sin((seed + 1) * 0.731 * (i + 1)) +
               std::cos((seed + 2) * 0.417 * (i + 1));
    }
    x /= x.Norml2();
    double previous = 0.0;
    for (int iteration = 0; iteration < 400; ++iteration) {
        numerator.Mult(x, ax);
        inverse.Mult(ax, next);
        const double norm = next.Norml2();
        if (!(norm > 0.0) || !std::isfinite(norm)) {
            throw std::runtime_error("Generalized power iteration produced a non-finite vector");
        }
        next /= norm;
        x = next;
        const double value = rayleigh(numerator, denominator, x);
        if (iteration > 20 && std::abs(value - previous) <= 1.0e-11 * std::abs(value)) {
            return value;
        }
        previous = value;
    }
    return rayleigh(numerator, denominator, x);
}

Spectrum generalizedSpectrum(const mfem::DenseMatrix& approximation,
                             const mfem::DenseMatrix& exact)
{
    double maximum = 0.0;
    double inverse_minimum = 0.0;
    for (int seed = 0; seed < 3; ++seed) {
        maximum = std::max(maximum,
            largestGeneralizedEigenvalue(approximation, exact, seed));
        inverse_minimum = std::max(inverse_minimum,
            largestGeneralizedEigenvalue(exact, approximation, seed));
    }
    const double minimum = 1.0 / inverse_minimum;
    if (!(minimum > 0.0) || !(maximum >= minimum) || !std::isfinite(maximum)) {
        throw std::runtime_error("Invalid quotient-space generalized spectrum");
    }
    return {minimum, maximum, maximum / minimum, 2.0 / (minimum + maximum)};
}

mfem::DenseMatrix quotientBasis(const mfem::DenseMatrix& mass)
{
    const int size = mass.Height();
    mfem::Vector mass_one(size);
    for (int row = 0; row < size; ++row) {
        mass_one[row] = 0.0;
        for (int column = 0; column < size; ++column) {
            mass_one[row] += mass(row, column);
        }
    }
    double volume = 0.0;
    for (int i = 0; i < size; ++i) { volume += mass_one[i]; }
    mfem::DenseMatrix basis(size, size - 1);
    basis = 0.0;
    for (int column = 0; column < size - 1; ++column) {
        basis(column, column) = 1.0;
        const double alpha = mass_one[column] / volume;
        for (int row = 0; row < size; ++row) { basis(row, column) -= alpha; }
    }
    return basis;
}

mfem::DenseMatrix restrictToQuotient(const mfem::DenseMatrix& matrix,
                                     const mfem::DenseMatrix& basis)
{
    mfem::DenseMatrix product(matrix.Height(), basis.Width());
    mfem::Mult(matrix, basis, product);
    mfem::DenseMatrix reduced(basis.Width());
    mfem::MultAtB(basis, product, reduced);
    return reduced;
}

mfem::DenseMatrix diagonalMatrix(const mfem::DenseMatrix& matrix)
{
    mfem::DenseMatrix result(matrix.Height());
    result = 0.0;
    for (int i = 0; i < matrix.Height(); ++i) { result(i, i) = matrix(i, i); }
    return result;
}

void printSpectrum(const std::string& name, const Spectrum& spectrum)
{
    std::cout << ' ' << name << "_optimal_scale=" << spectrum.optimal_scale
              << ' ' << name << "_generalized_eigenvalue_min=" << spectrum.minimum
              << ' ' << name << "_generalized_eigenvalue_max=" << spectrum.maximum
              << ' ' << name << "_condition_estimate=" << spectrum.condition;
}

int schurMinresIterations(const mfem::DenseMatrix& exact,
                          const mfem::DenseMatrix& approximation,
                          const mfem::Vector& mode)
{
    mfem::Vector rhs(mode.Size()), solution(mode.Size());
    exact.Mult(mode, rhs);
    solution = 0.0;
    mfem::DenseMatrix approximation_copy(approximation);
    mfem::DenseMatrixInverse preconditioner(approximation_copy, true);
    mfem::MINRESSolver solver;
    solver.SetOperator(exact);
    solver.SetPreconditioner(preconditioner);
    solver.SetRelTol(1.0e-10);
    solver.SetAbsTol(1.0e-14);
    solver.SetMaxIter(500);
    solver.SetPrintLevel(0);
    solver.Mult(rhs, solution);
    if (!solver.GetConverged()) {
        throw std::runtime_error("Quotient-space Schur MINRES did not converge");
    }
    return solver.GetNumIterations();
}

int velocityJacobiCgIterations(const mfem::DenseMatrix& exact,
                               const mfem::Vector& mode)
{
    mfem::Vector rhs(mode.Size()), solution(mode.Size());
    exact.Mult(mode, rhs);
    solution = 0.0;
    mfem::DenseMatrix diagonal = diagonalMatrix(exact);
    mfem::DenseMatrixInverse preconditioner(diagonal, true);
    mfem::CGSolver solver;
    solver.SetOperator(exact);
    solver.SetPreconditioner(preconditioner);
    solver.SetRelTol(1.0e-10);
    solver.SetAbsTol(1.0e-14);
    solver.SetMaxIter(500);
    solver.SetPrintLevel(0);
    solver.Mult(rhs, solution);
    if (!solver.GetConverged()) {
        throw std::runtime_error("Velocity Jacobi-preconditioned CG did not converge");
    }
    return solver.GetNumIterations();
}

void runLevel(int cells)
{
    mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
        cells, cells, mfem::Element::QUADRILATERAL, true, 1.0, 1.0);
    mfem::H1_FECollection velocity_collection(2, 2);
    mfem::H1_FECollection pressure_collection(1, 2);
    mfem::FiniteElementSpace velocity(&mesh, &velocity_collection, 2);
    mfem::FiniteElementSpace pressure(&mesh, &pressure_collection);

    mfem::BilinearForm diffusion(&velocity);
    diffusion.AddDomainIntegrator(new mfem::VectorDiffusionIntegrator);
    mfem::MixedBilinearForm divergence(&velocity, &pressure);
    divergence.AddDomainIntegrator(new mfem::VectorDivergenceIntegrator);
    mfem::Array<int> boundary(mesh.bdr_attributes.Max());
    boundary = 1;
    mfem::GridFunction zero(&velocity);
    zero = 0.0;
    mfem::LinearForm rhs(&velocity);
    rhs = 0.0;
    rhs.Assemble();
    diffusion.Assemble();
    diffusion.EliminateEssentialBC(boundary, zero, rhs);
    divergence.Assemble();
    divergence.EliminateTrialEssentialBC(boundary);
    diffusion.Finalize();
    divergence.Finalize();

    mfem::DenseMatrix A, B;
    diffusion.SpMat().ToDenseMatrix(A);
    divergence.SpMat().ToDenseMatrix(B);
    mfem::DenseMatrixInverse inverse(A, true);
    mfem::DenseMatrix exact(pressure.GetVSize());
    exact = 0.0;
    mfem::Vector rhs_column(A.Height()), solved(A.Height());
    for (int column = 0; column < pressure.GetVSize(); ++column) {
        for (int i = 0; i < A.Height(); ++i) { rhs_column[i] = B(column, i); }
        inverse.Mult(rhs_column, solved);
        for (int row = 0; row < pressure.GetVSize(); ++row) {
            for (int i = 0; i < A.Height(); ++i) {
                exact(row, column) += B(row, i) * solved[i];
            }
        }
    }

    mfem::Vector inverse_diagonal(A.Height());
    for (int i = 0; i < A.Height(); ++i) { inverse_diagonal[i] = 1.0 / A(i, i); }
    mfem::DenseMatrix complete_diagonal_schur(pressure.GetVSize());
    complete_diagonal_schur = 0.0;
    for (int row = 0; row < pressure.GetVSize(); ++row) {
        for (int column = 0; column < pressure.GetVSize(); ++column) {
            for (int i = 0; i < A.Height(); ++i) {
                complete_diagonal_schur(row, column) +=
                    B(row, i) * inverse_diagonal[i] * B(column, i);
            }
        }
    }
    mfem::BilinearForm mass(&pressure);
    mass.AddDomainIntegrator(new mfem::MassIntegrator);
    mass.Assemble();
    mass.Finalize();
    mfem::DenseMatrix mass_dense;
    mass.SpMat().ToDenseMatrix(mass_dense);

    const mfem::DenseMatrix basis = quotientBasis(mass_dense);
    const mfem::DenseMatrix quotient_exact = restrictToQuotient(exact, basis);
    const mfem::DenseMatrix quotient_mass = restrictToQuotient(mass_dense, basis);
    const mfem::DenseMatrix quotient_complete =
        restrictToQuotient(complete_diagonal_schur, basis);
    const mfem::DenseMatrix quotient_legacy_full_diagonal =
        restrictToQuotient(diagonalMatrix(complete_diagonal_schur), basis);
    const mfem::DenseMatrix quotient_legacy_partial_diagonal =
        restrictToQuotient(diagonalMatrix(mass_dense), basis);

    const Spectrum velocity_jacobi_spectrum =
        generalizedSpectrum(diagonalMatrix(A), A);
    mfem::VectorFunctionCoefficient analytic_velocity(2, analyticVelocity);
    mfem::GridFunction projected_velocity(&velocity);
    projected_velocity.ProjectCoefficient(analytic_velocity);
    const int velocity_jacobi_iterations =
        velocityJacobiCgIterations(A, projected_velocity);

    mfem::FunctionCoefficient analytic_pressure(analyticPressure);
    mfem::GridFunction projected_pressure(&pressure);
    projected_pressure.ProjectCoefficient(analytic_pressure);
    mfem::Vector mass_one(pressure.GetVSize());
    mfem::Vector one(pressure.GetVSize());
    one = 1.0;
    mass_dense.Mult(one, mass_one);
    const double mean = dot(mass_one, projected_pressure) / dot(mass_one, one);
    projected_pressure.Add(-mean, one);
    mfem::Vector manufactured_velocity_rhs(A.Height());
    mfem::Vector pressure_coupling(A.Height());
    mfem::Vector manufactured_pressure_rhs(B.Height());
    A.Mult(projected_velocity, manufactured_velocity_rhs);
    B.MultTranspose(projected_pressure, pressure_coupling);
    manufactured_velocity_rhs += pressure_coupling;
    B.Mult(projected_velocity, manufactured_pressure_rhs);
    mfem::Vector quotient_mode(basis.Width());
    for (int i = 0; i < quotient_mode.Size(); ++i) {
        quotient_mode[i] = projected_pressure[i] - projected_pressure[pressure.GetVSize() - 1];
    }

    const Spectrum mass_spectrum = generalizedSpectrum(quotient_mass, quotient_exact);
    const Spectrum complete_spectrum = generalizedSpectrum(quotient_complete, quotient_exact);
    const Spectrum legacy_full_spectrum = generalizedSpectrum(
        quotient_legacy_full_diagonal, quotient_exact);
    const Spectrum legacy_partial_spectrum = generalizedSpectrum(
        quotient_legacy_partial_diagonal, quotient_exact);
    const int mass_iterations = schurMinresIterations(
        quotient_exact, quotient_mass, quotient_mode);
    const int complete_iterations = schurMinresIterations(
        quotient_exact, quotient_complete, quotient_mode);
    const int legacy_full_iterations = schurMinresIterations(
        quotient_exact, quotient_legacy_full_diagonal, quotient_mode);
    const int legacy_partial_iterations = schurMinresIterations(
        quotient_exact, quotient_legacy_partial_diagonal, quotient_mode);

    std::cout << std::setprecision(17)
              << "cells=" << cells << " velocity_dofs=" << velocity.GetVSize()
              << " pressure_dofs=" << pressure.GetVSize()
              << " velocity_family=H1 velocity_order=2 velocity_components=2"
              << " pressure_family=H1 pressure_order=1 pressure_components=1"
              << " quotient_dofs=" << basis.Width()
              << " quotient_constraint=mass_weighted_mean_zero"
              << " pressure_nullspace=constant_mode"
              << " rhs_identity=manufactured_nonzero_velocity_pressure"
              << " manufactured_velocity_norm=" << projected_velocity.Norml2()
              << " manufactured_pressure_norm=" << projected_pressure.Norml2()
              << " velocity_rhs_norm=" << manufactured_velocity_rhs.Norml2()
              << " pressure_rhs_norm=" << manufactured_pressure_rhs.Norml2()
              << " true_schur_operator=B_Ainv_Bt"
              << " pressure_mass_operator=pressure_mass"
              << " complete_diagonal_schur_operator=B_diagAinv_Bt"
              << " legacy_full_diagonal_operator=diag_B_diagAinv_Bt"
              << " legacy_partial_diagonal_operator=diag_pressure_mass"
              << " production_pressure_model=pressure_mass"
              << " production_pressure_inverse=pressure_mass_quotient_chebyshev5"
              << " production_velocity_operator=Q2_vector_diffusion"
              << " production_velocity_inverse=component_boomeramg8";
    printSpectrum("velocity_jacobi", velocity_jacobi_spectrum);
    printSpectrum("pressure_mass", mass_spectrum);
    printSpectrum("complete_diagonal_schur", complete_spectrum);
    printSpectrum("legacy_full_diagonal", legacy_full_spectrum);
    printSpectrum("legacy_partial_diagonal", legacy_partial_spectrum);
    std::cout << " velocity_jacobi_cg_iterations=" << velocity_jacobi_iterations
              << " pressure_mass_schur_minres_iterations=" << mass_iterations
              << " production_pressure_model_schur_minres_iterations=" << mass_iterations
              << " complete_diagonal_schur_minres_iterations=" << complete_iterations
              << " legacy_full_diagonal_schur_minres_iterations=" << legacy_full_iterations
              << " legacy_partial_diagonal_schur_minres_iterations=" << legacy_partial_iterations;
    std::cout << " stokes_pressure_lor_applicability=not_applicable"
              << " stokes_velocity_lor_capability=not_implemented"
              << " stokes_velocity_amg_capability=implemented"
              << " stokes_pressure_amg_capability=not_implemented\n";
}

} // namespace

int main()
{
    try {
        const Nexus::PressureCapability capability{
            "stokes", "pressure_mass", false, false, false};
        Nexus::PressureSolverService::validateCapability(capability);
        for (const int cells : {2, 4, 8}) { runLevel(cells); }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "[Fatal] " << error.what() << std::endl;
        return 1;
    }
}
