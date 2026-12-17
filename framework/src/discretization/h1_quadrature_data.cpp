#include "nexus/discretization/h1_quadrature_data.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace Nexus {
bool H1QuadratureData::supports(const mfem::FiniteElementSpace& space) {
    return space.GetVDim() == 1 && dynamic_cast<const mfem::H1_FECollection*>(space.FEColl());
}
bool H1QuadratureData::matches(const mfem::FiniteElementSpace& space,
                               const mfem::IntegrationRule& rule) const {
    return space_ == &space && rule_ == &rule && space_sequence_ == space.GetSequence() &&
           mesh_sequence_ == space.GetMesh()->GetSequence() && nodes_sequence_ == space.GetMesh()->GetNodesSequence();
}
H1QuadratureData::H1QuadratureData(mfem::FiniteElementSpace& space,
                                   const mfem::IntegrationRule& rule, bool gradients)
    : space_(&space), rule_(&rule), restriction_(nullptr), gradients_(gradients) {
    if (!supports(space)) throw std::runtime_error("Compact volume data requires scalar H1");
    space_sequence_ = space.GetSequence();
    mesh_sequence_ = space.GetMesh()->GetSequence();
    nodes_sequence_ = space.GetMesh()->GetNodesSequence();
    const auto* typical = space.GetTypicalFE();
    nd_ = typical->GetDof();
    nq_ = rule.GetNPoints();
    ne_ = space.GetNE();
    dim_ = space.GetMesh()->SpaceDimension();
    ref_dim_ = space.GetMesh()->Dimension();
    mfem::Array<int> dofs;
    for (int e = 0; e < ne_; ++e) {
        const auto* fe = space.GetFE(e);
        if (fe->GetDof() != nd_ || fe->GetOrder() != typical->GetOrder() ||
            fe->GetGeomType() != typical->GetGeomType())
            throw std::runtime_error("Volume evaluation requires uniform element topology/order");
        if (space.GetElementVDofs(e, dofs))
            throw std::runtime_error("Volume evaluation does not support nontrivial element DOF transformations");
        if (dofs.Size() != nd_) throw std::runtime_error("Volume evaluation DOF layout mismatch");
    }
    restriction_ = space.GetElementRestriction(mfem::ElementDofOrdering::NATIVE);
    if (!restriction_ || restriction_->Height() != ne_ * nd_)
        throw std::runtime_error("Compact volume data requires native H1 element restriction");
    shape_.SetSize(nq_ * nd_);
    ref_gradient_.SetSize(gradients_ ? nq_ * nd_ * ref_dim_ : 0);
    weights_.SetSize(ne_ * nq_);
    attributes_.SetSize(ne_);
    auto* shape = shape_.HostWrite();
    auto* ref_grad = gradients_ ? ref_gradient_.HostWrite() : nullptr;
    auto* weights = weights_.HostWrite();
    auto* attributes = attributes_.HostWrite();
    mfem::Vector value(nd_);
    mfem::DenseMatrix ref_deriv(nd_, ref_dim_);
    for (int q = 0; q < nq_; ++q) {
        typical->CalcShape(rule.IntPoint(q), value);
        for (int j = 0; j < nd_; ++j) shape[q * nd_ + j] = value[j];
        if (gradients_) {
            typical->CalcDShape(rule.IntPoint(q), ref_deriv);
            for (int j = 0; j < nd_; ++j)
                for (int a = 0; a < ref_dim_; ++a)
                    ref_grad[(q * nd_ + j) * ref_dim_ + a] = ref_deriv(j, a);
        }
    }
    const int jac_stride = ref_dim_ * dim_;
    std::vector<double> inv_j_all(gradients_ ? static_cast<std::size_t>(ne_) * nq_ * jac_stride : 0);
    affine_ = gradients_;
    for (int e = 0; e < ne_; ++e) {
        attributes[e] = space.GetMesh()->GetAttribute(e);
        auto* tr = space.GetElementTransformation(e);
        for (int q = 0; q < nq_; ++q) {
            tr->SetIntPoint(&rule.IntPoint(q));
            const int p = e * nq_ + q;
            weights[p] = rule.IntPoint(q).weight * tr->Weight();
            if (gradients_) {
                const auto& invJ = tr->InverseJacobian();
                if (invJ.Height() != ref_dim_ || invJ.Width() != dim_)
                    throw std::runtime_error("Unexpected inverse Jacobian dimension");
                const std::size_t base = static_cast<std::size_t>(p) * jac_stride;
                const std::size_t base0 = static_cast<std::size_t>(e) * nq_ * jac_stride;
                for (int a = 0; a < ref_dim_; ++a) {
                    for (int d = 0; d < dim_; ++d) {
                        const double entry = invJ(a, d);
                        inv_j_all[base + a * dim_ + d] = entry;
                        if (q > 0 && affine_) {
                            const double ref0 = inv_j_all[base0 + a * dim_ + d];
                            if (std::abs(entry - ref0) > 1.0e-14 * std::max(1.0, std::abs(ref0)))
                                affine_ = false;
                        }
                    }
                }
            }
        }
    }
    if (gradients_) {
        inv_jacobian_.SetSize((affine_ ? ne_ : ne_ * nq_) * jac_stride);
        auto* dst = inv_jacobian_.HostWrite();
        if (affine_) {
            for (int e = 0; e < ne_; ++e) {
                const std::size_t src_base = static_cast<std::size_t>(e) * nq_ * jac_stride;
                const std::size_t dst_base = static_cast<std::size_t>(e) * jac_stride;
                for (int k = 0; k < jac_stride; ++k) dst[dst_base + k] = inv_j_all[src_base + k];
            }
        } else {
            std::copy(inv_j_all.begin(), inv_j_all.end(), dst);
        }
    } else {
        inv_jacobian_.SetSize(0);
    }
    shape_.UseDevice(true);
    ref_gradient_.UseDevice(true);
    inv_jacobian_.UseDevice(true);
    weights_.UseDevice(true);
    attributes_.UseDevice();

    // Self-verified 1D tensor-product metadata for CPU sum factorization.
    const auto geom = typical->GetGeomType();
    if (ref_dim_ == dim_ && (dim_ == 2 || dim_ == 3) &&
        ((dim_ == 2 && geom == mfem::Geometry::SQUARE) ||
         (dim_ == 3 && geom == mfem::Geometry::CUBE))) {
        if (const auto* tbe = dynamic_cast<const mfem::TensorBasisElement*>(typical)) {
            const int nd1 = static_cast<int>(std::lround(std::pow(nd_, 1.0 / dim_)));
            const int nq1 = static_cast<int>(std::lround(std::pow(nq_, 1.0 / dim_)));
            const int nd_pow = (dim_ == 2) ? nd1 * nd1 : nd1 * nd1 * nd1;
            const int nq_pow = (dim_ == 2) ? nq1 * nq1 : nq1 * nq1 * nq1;
            if (nd1 >= 1 && nq1 >= 1 && nd1 <= 8 && nq1 <= 16 && nd_pow == nd_ && nq_pow == nq_) {
                bool ok = true;
                const auto& dof_map = tbe->GetDofMap();
                lex_to_native_.resize(nd_);
                if (dof_map.Size() == 0) {
                    for (int i = 0; i < nd_; ++i) lex_to_native_[i] = i;
                } else if (dof_map.Size() == nd_) {
                    for (int i = 0; i < nd_; ++i) {
                        lex_to_native_[i] = dof_map[i];
                        if (lex_to_native_[i] < 0 || lex_to_native_[i] >= nd_) ok = false;
                    }
                } else {
                    ok = false;
                }
                std::vector<double> x1d(nq1, 0.0);
                if (ok) {
                    for (int q1 = 0; q1 < nq1; ++q1) x1d[q1] = rule.IntPoint(q1).x;
                    for (int q = 0; q < nq_; ++q) {
                        const auto& ip = rule.IntPoint(q);
                        const int qx = q % nq1;
                        const int qy = (q / nq1) % nq1;
                        const int qz = q / (nq1 * nq1);
                        if (std::abs(ip.x - x1d[qx]) > 1.0e-14 ||
                            std::abs(ip.y - x1d[qy]) > 1.0e-14 ||
                            (dim_ == 3 && std::abs(ip.z - x1d[qz]) > 1.0e-14)) {
                            ok = false;
                            break;
                        }
                    }
                }
                if (ok) {
                    b1d_.resize(nq1 * nd1);
                    g1d_.resize(nq1 * nd1);
                    const auto& b1d_eval = tbe->GetBasis1D();
                    mfem::Vector b_tmp(nd1), g_tmp(nd1);
                    for (int q1 = 0; q1 < nq1; ++q1) {
                        b1d_eval.Eval(x1d[q1], b_tmp, g_tmp);
                        if (b_tmp.Size() != nd1 || g_tmp.Size() != nd1) {
                            ok = false;
                            break;
                        }
                        for (int i1 = 0; i1 < nd1; ++i1) {
                            b1d_[q1 * nd1 + i1] = b_tmp[i1];
                            g1d_[q1 * nd1 + i1] = g_tmp[i1];
                        }
                    }
                }
                if (ok) {
                    const auto* ref_shape = shape_.HostRead();
                    const auto* ref_g = gradients_ ? ref_gradient_.HostRead() : nullptr;
                    for (int q = 0; q < nq_ && ok; ++q) {
                        const int qx = q % nq1;
                        const int qy = (q / nq1) % nq1;
                        const int qz = q / (nq1 * nq1);
                        for (int i = 0; i < nd_ && ok; ++i) {
                            const int ix = i % nd1;
                            const int iy = (i / nd1) % nd1;
                            const int iz = i / (nd1 * nd1);
                            const int nat = lex_to_native_[i];
                            const double bx = b1d_[qx * nd1 + ix], by = b1d_[qy * nd1 + iy];
                            const double bz = (dim_ == 3) ? b1d_[qz * nd1 + iz] : 1.0;
                            if (std::abs(bx * by * bz - ref_shape[q * nd_ + nat]) > 1.0e-13) ok = false;
                            if (gradients_) {
                                const double gx = g1d_[qx * nd1 + ix], gy = g1d_[qy * nd1 + iy];
                                const double gz = (dim_ == 3) ? g1d_[qz * nd1 + iz] : 0.0;
                                const double rx = gx * by * bz;
                                const double ry = bx * gy * bz;
                                const double rz = (dim_ == 3) ? bx * by * gz : 0.0;
                                const int gbase = (q * nd_ + nat) * ref_dim_;
                                if (std::abs(rx - ref_g[gbase + 0]) > 1.0e-13 ||
                                    std::abs(ry - ref_g[gbase + 1]) > 1.0e-13 ||
                                    (dim_ == 3 && std::abs(rz - ref_g[gbase + 2]) > 1.0e-13))
                                    ok = false;
                            }
                        }
                    }
                }
                if (ok) {
                    tensor_ = true;
                    nd1_ = nd1;
                    nq1_ = nq1;
                } else {
                    lex_to_native_.clear();
                    b1d_.clear();
                    g1d_.clear();
                }
            }
        }
    }
}
} // namespace Nexus
