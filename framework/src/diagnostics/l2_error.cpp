#include "nexus/diagnostics/l2_error.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace Nexus {
int l2IntegrationOrder(double requested, int field_order) {
    if (!std::isfinite(requested) || requested != std::floor(requested) ||
        requested < -2 || requested > std::numeric_limits<int>::max())
        throw std::runtime_error("L2 integration_order must be -2, -1, or a nonnegative integer");
    return requested == -2 ? std::max(2, 2 * field_order + 1) : int(requested);
}

double relativeL2Error(double error, double reference_norm) {
    if (reference_norm == 0.)
        throw std::runtime_error("Relative L2 reference norm is zero");
    if (!std::isfinite(reference_norm) || reference_norm < 0.)
        throw std::runtime_error("Relative L2 reference norm must be finite and positive");
    return error / reference_norm;
}

namespace {
template <class SquaredValue>
double referenceNorm(const mfem::FiniteElementSpace &space, int order,
                     SquaredValue squared_value) {
    double squared_norm = 0.;
    for (int e = 0; e < space.GetNE(); ++e) {
        const auto &fe = *space.GetFE(e);
        const auto &rule = mfem::IntRules.Get(fe.GetGeomType(),
                                             order < 0 ? 2 * fe.GetOrder() + 3 : order);
        auto &tr = *space.GetElementTransformation(e);
        double element_norm = 0.;
        for (int q = 0; q < rule.GetNPoints(); ++q) {
            const auto &ip = rule.IntPoint(q);
            tr.SetIntPoint(&ip);
            element_norm += ip.weight * tr.Weight() * squared_value(tr, ip);
        }
        // Match the error numerator also for rules with negative weights.
        squared_norm += std::abs(element_norm);
    }
    if (const auto *parallel = dynamic_cast<const mfem::ParFiniteElementSpace *>(&space))
        MPI_Allreduce(MPI_IN_PLACE, &squared_norm, 1, MPI_DOUBLE, MPI_SUM, parallel->GetComm());
    return std::sqrt(squared_norm);
}
} // namespace

double referenceL2Norm(const mfem::FiniteElementSpace &space, mfem::Coefficient &exact,
                       int order) {
    return referenceNorm(space, order, [&](auto &tr, const auto &ip) {
        const double value = exact.Eval(tr, ip);
        return value * value;
    });
}

double referenceL2Norm(const mfem::FiniteElementSpace &space, mfem::VectorCoefficient &exact,
                       int order) {
    mfem::Vector value(exact.GetVDim());
    return referenceNorm(space, order, [&](auto &tr, const auto &ip) {
        exact.Eval(value, tr, ip);
        return value * value;
    });
}

double vectorL2Error(const mfem::GridFunction &field, mfem::VectorCoefficient &exact,
                     int order, bool relative) {
    if (!field.FESpace() || field.VectorDim() != exact.GetVDim())
        throw std::runtime_error("Vector L2 reference dimension must match the field");
    const mfem::IntegrationRule *rules[mfem::Geometry::NumGeom];
    for (int g = 0; g < mfem::Geometry::NumGeom; ++g)
        rules[g] = &mfem::IntRules.Get(g, std::max(0, order));
    const double error = field.ComputeL2Error(exact, order < 0 ? nullptr : rules);
    return relative ? relativeL2Error(error, referenceL2Norm(*field.FESpace(), exact, order))
                    : error;
}
} // namespace Nexus
