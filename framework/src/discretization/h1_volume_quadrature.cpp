#include "nexus/runtime/performance.hpp"
#include "nexus/discretization/h1_volume_quadrature.hpp"

#include <stdexcept>

namespace Nexus {

H1VolumeQuadrature::H1VolumeQuadrature(mfem::FiniteElementSpace& space,
                                         const mfem::IntegrationRule& rule)
    : space_(space), prolongation_(space.GetProlongationMatrix()),
      restriction_(space.GetElementRestriction(mfem::ElementDofOrdering::NATIVE)),
      elements_(space.GetNE()), dofs_per_element_(space.GetTypicalFE()->GetDof()),
      points_per_element_(rule.GetNPoints()), dimension_(space.GetMesh()->SpaceDimension())
{
    if (space.GetVDim() != 1 || !restriction_ ||
        !dynamic_cast<const mfem::H1_FECollection*>(space.FEColl()) ||
        restriction_->Height() != elements_ * dofs_per_element_) {
        throw std::runtime_error("Volume quadrature requires uniform scalar H1 elements");
    }
    basis_.SetSize(points_per_element_ * dofs_per_element_);
    gradients_.SetSize(points() * dofs_per_element_ * dimension_);
    weights_.SetSize(points());
    local_.SetSize(space.GetVSize());
    element_.SetSize(restriction_->Height());
    local_.UseDevice(true);
    element_.UseDevice(true);

    auto* basis = basis_.HostWrite();
    auto* gradients = gradients_.HostWrite();
    auto* weights = weights_.HostWrite();
    const auto* typical = space.GetTypicalFE();
    mfem::Vector shape(dofs_per_element_);
    mfem::DenseMatrix dshape(dofs_per_element_, dimension_);
    for (int q = 0; q < points_per_element_; ++q) {
        typical->CalcShape(rule.IntPoint(q), shape);
        for (int j = 0; j < dofs_per_element_; ++j) {
            basis[q * dofs_per_element_ + j] = shape[j];
        }
    }
    for (int e = 0; e < elements_; ++e) {
        const auto* fe = space.GetFE(e);
        if (fe->GetGeomType() != typical->GetGeomType() ||
            fe->GetOrder() != typical->GetOrder()) {
            throw std::runtime_error("Volume quadrature received mixed element geometry or order");
        }
        auto* transformation = space.GetElementTransformation(e);
        for (int q = 0; q < points_per_element_; ++q) {
            const auto& point = rule.IntPoint(q);
            transformation->SetIntPoint(&point);
            fe->CalcPhysDShape(*transformation, dshape);
            const int index = e * points_per_element_ + q;
            weights[index] = point.weight * transformation->Weight();
            for (int j = 0; j < dofs_per_element_; ++j) {
                for (int d = 0; d < dimension_; ++d) {
                    gradients[(index * dofs_per_element_ + j) * dimension_ + d] = dshape(j, d);
                }
            }
        }
    }
}

void H1VolumeQuadrature::interpolate(const mfem::Vector& true_values, mfem::Vector& values,
                                     mfem::Vector& derivatives) const
{
    PerformanceScope profile("thermal.interpolate");
    if (true_values.Size() != space_.GetTrueVSize()) {
        throw std::runtime_error("Volume quadrature input uses a different true DOF layout");
    }
    if (prolongation_) {
        prolongation_->Mult(true_values, local_);
        restriction_->Mult(local_, element_);
    } else {
        restriction_->Mult(true_values, element_);
    }
    const int nd = dofs_per_element_;
    const int nq = points_per_element_;
    const int dim = dimension_;
    values.SetSize(points());
    derivatives.SetSize(points() * dim);
    values.UseDevice(true);
    derivatives.UseDevice(true);
    const auto* x = element_.Read();
    const auto* shape = basis_.Read();
    const auto* gradient = gradients_.Read();
    auto* u = values.Write();
    auto* du = derivatives.Write();
    mfem::forall(points(), [=] MFEM_HOST_DEVICE (int i) {
        const int element = i / nq;
        const int point = i % nq;
        double value = 0.0;
        for (int j = 0; j < nd; ++j) {
            value += shape[point * nd + j] * x[element * nd + j];
        }
        u[i] = value;
        for (int d = 0; d < dim; ++d) {
            double derivative = 0.0;
            for (int j = 0; j < nd; ++j) {
                derivative += gradient[(i * nd + j) * dim + d] * x[element * nd + j];
            }
            du[i * dim + d] = derivative;
        }
    });
}

void H1VolumeQuadrature::integrate(const mfem::Vector& values, const mfem::Vector& flux,
                                   mfem::Vector& result) const
{
    PerformanceScope profile("thermal.integrate");
    if (values.Size() != points() || flux.Size() != points() * dimension_) {
        throw std::runtime_error("Volume quadrature integrand has the wrong layout");
    }
    const int nd = dofs_per_element_;
    const int nq = points_per_element_;
    const int dim = dimension_;
    const auto* u = values.Read();
    const auto* f = flux.Read();
    const auto* shape = basis_.Read();
    const auto* gradient = gradients_.Read();
    const auto* weights = weights_.Read();
    auto* element_output = element_.Write();
    mfem::forall(element_.Size(), [=] MFEM_HOST_DEVICE (int i) {
        const int element = i / nd;
        const int dof = i % nd;
        double sum = 0.0;
        for (int q = 0; q < nq; ++q) {
            const int point = element * nq + q;
            double value = shape[q * nd + dof] * u[point];
            for (int d = 0; d < dim; ++d) {
                value += gradient[(point * nd + dof) * dim + d] * f[point * dim + d];
            }
            sum += weights[point] * value;
        }
        element_output[i] = sum;
    });
    result.SetSize(space_.GetTrueVSize());
    result.UseDevice(true);
    if (prolongation_) {
        restriction_->MultTranspose(element_, local_);
        prolongation_->MultTranspose(local_, result);
    } else {
        restriction_->MultTranspose(element_, result);
    }
}

std::unique_ptr<mfem::SparseMatrix> H1VolumeQuadrature::assemble(
    const mfem::Vector& reaction, const mfem::Vector& diffusivity,
    const mfem::Vector& flux_derivative) const
{
    if (prolongation_ || reaction.Size() != points() || diffusivity.Size() != points() ||
        flux_derivative.Size() != points() * dimension_) {
        throw std::runtime_error("Full volume assembly requires a conforming serial space and matching quadrature data");
    }
    auto result = std::make_unique<mfem::SparseMatrix>(space_.GetTrueVSize());
    const auto* reaction_data = reaction.HostRead();
    const auto* diffusivity_data = diffusivity.HostRead();
    const auto* derivative_data = flux_derivative.HostRead();
    const auto* shape = basis_.HostRead();
    const auto* gradient = gradients_.HostRead();
    const auto* weights = weights_.HostRead();
    mfem::DenseMatrix element(dofs_per_element_);
    mfem::Array<int> dofs;
    for (int e = 0; e < elements_; ++e) {
        element = 0.0;
        for (int q = 0; q < points_per_element_; ++q) {
            const int point = e * points_per_element_ + q;
            for (int i = 0; i < dofs_per_element_; ++i) {
                const double test = shape[q * dofs_per_element_ + i];
                const auto* test_gradient = gradient + (point * dofs_per_element_ + i) * dimension_;
                for (int j = 0; j < dofs_per_element_; ++j) {
                    const double trial = shape[q * dofs_per_element_ + j];
                    const auto* trial_gradient = gradient + (point * dofs_per_element_ + j) * dimension_;
                    double entry = reaction_data[point] * test * trial;
                    for (int d = 0; d < dimension_; ++d) {
                        entry += test_gradient[d] * (diffusivity_data[point] * trial_gradient[d] +
                            derivative_data[point * dimension_ + d] * trial);
                    }
                    element(i, j) += weights[point] * entry;
                }
            }
        }
        space_.GetElementDofs(e, dofs);
        result->AddSubMatrix(dofs, dofs, element);
    }
    result->Finalize();
    return result;
}

} // namespace Nexus
