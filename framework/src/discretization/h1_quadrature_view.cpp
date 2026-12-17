#include "nexus/discretization/volume_quadrature.hpp"
#include <algorithm>

namespace Nexus {
namespace {
void interpolateChannels(int nd, int nq, int nc, int np, int dim, int ref_dim, bool affine,
                         const double* x, const double* shape, const double* ref_grad,
                         const double* inv_jac, const int* channel, double* y) {
    mfem::forall(np, [=] MFEM_HOST_DEVICE(int p) {
        const int e = p / nq, q = p % nq;
        const int jidx = (affine ? e : p) * ref_dim * dim;
        for (int c = 0; c < nc; ++c) {
            const int d = channel[c];
            double sum = 0.0;
            if (d < 0) {
                for (int j = 0; j < nd; ++j)
                    sum += shape[q * nd + j] * x[e * nd + j];
            } else {
                for (int j = 0; j < nd; ++j) {
                    double phys_g = 0.0;
                    const int gbase = (q * nd + j) * ref_dim;
                    for (int a = 0; a < ref_dim; ++a)
                        phys_g += ref_grad[gbase + a] * inv_jac[jidx + a * dim + d];
                    sum += phys_g * x[e * nd + j];
                }
            }
            y[c * np + p] = sum;
        }
    });
}
void integrateChannels(int ne, int nd, int nq, int nc, int np, int dim, int ref_dim, bool affine,
                       const double* f, const double* shape, const double* ref_grad,
                       const double* inv_jac, const double* weights, const int* channel, double* z) {
    mfem::forall(ne * nd, [=] MFEM_HOST_DEVICE(int i) {
        const int e = i / nd, j = i % nd;
        double sum = 0.0;
        for (int q = 0; q < nq; ++q) {
            const int p = e * nq + q;
            const int jidx = (affine ? e : p) * ref_dim * dim;
            double value = 0.0;
            for (int c = 0; c < nc; ++c) {
                const int d = channel[c];
                if (d < 0) {
                    value += shape[q * nd + j] * f[c * np + p];
                } else {
                    double phys_g = 0.0;
                    const int gbase = (q * nd + j) * ref_dim;
                    for (int a = 0; a < ref_dim; ++a)
                        phys_g += ref_grad[gbase + a] * inv_jac[jidx + a * dim + d];
                    value += phys_g * f[c * np + p];
                }
            }
            sum += weights[p] * value;
        }
        z[i] = sum;
    });
}

void interpolateCpuH1(const H1QuadratureData& h1, int nc, const int* ch,
                      const double* x, double* y) {
    const int ne = h1.elements(), nd = h1.dofsPerElement(), nq = h1.pointsPerElement();
    const int np = ne * nq, dim = h1.dimension(), ref_dim = h1.refDimension();
    const bool affine = h1.isAffine();
    const double* inv_j = h1.hasGradients() ? h1.invJacobian().HostRead() : nullptr;

    if (h1.isTensor() && dim == 2) {
        const int nd1 = h1.dofs1D(), nq1 = h1.points1D();
        const int* l2n = h1.lexToNative().data();
        const double* B = h1.shape1D().data();
        const double* G = h1.grad1D().data();
        bool need_val = false, need_grad = false;
        for (int c = 0; c < nc; ++c) {
            if (ch[c] < 0) need_val = true;
            else need_grad = true;
        }
        double tv[8 * 16], tg[8 * 16];
        double u_lex[64];
        for (int e = 0; e < ne; ++e) {
            const double* xe = x + e * nd;
            for (int i = 0; i < nd; ++i) u_lex[i] = xe[l2n[i]];
            for (int iy = 0; iy < nd1; ++iy) {
                const double* uy = u_lex + iy * nd1;
                for (int qx = 0; qx < nq1; ++qx) {
                    const double* bx = B + qx * nd1;
                    const double* gx = G + qx * nd1;
                    double sv = 0.0, sg = 0.0;
                    for (int ix = 0; ix < nd1; ++ix) {
                        sv += bx[ix] * uy[ix];
                        if (need_grad) sg += gx[ix] * uy[ix];
                    }
                    tv[iy * nq1 + qx] = sv;
                    if (need_grad) tg[iy * nq1 + qx] = sg;
                }
            }
            for (int qy = 0; qy < nq1; ++qy) {
                const double* by = B + qy * nd1;
                const double* gy = G + qy * nd1;
                for (int qx = 0; qx < nq1; ++qx) {
                    const int q = qy * nq1 + qx;
                    const int p = e * nq + q;
                    double val = 0.0, rx = 0.0, ry = 0.0;
                    for (int iy = 0; iy < nd1; ++iy) {
                        const double v = tv[iy * nq1 + qx];
                        if (need_val) val += by[iy] * v;
                        if (need_grad) {
                            rx += by[iy] * tg[iy * nq1 + qx];
                            ry += gy[iy] * v;
                        }
                    }
                    double pg[2] = {0.0, 0.0};
                    if (need_grad) {
                        const double* ij = inv_j + (affine ? e : p) * 4;
                        pg[0] = rx * ij[0] + ry * ij[2];
                        pg[1] = rx * ij[1] + ry * ij[3];
                    }
                    for (int c = 0; c < nc; ++c) {
                        y[c * np + p] = ch[c] < 0 ? val : pg[ch[c]];
                    }
                }
            }
        }
        return;
    }

    const double* shape = h1.shape().HostRead();
    const double* ref_grad = h1.hasGradients() ? h1.refGradient().HostRead() : nullptr;
    for (int e = 0; e < ne; ++e) {
        const double* xe = x + e * nd;
        for (int q = 0; q < nq; ++q) {
            const int p = e * nq + q;
            const double* ij = inv_j ? inv_j + (affine ? e : p) * ref_dim * dim : nullptr;
            for (int c = 0; c < nc; ++c) {
                const int d = ch[c];
                double sum = 0.0;
                if (d < 0) {
                    const double* s = shape + q * nd;
                    for (int j = 0; j < nd; ++j) sum += s[j] * xe[j];
                } else {
                    for (int j = 0; j < nd; ++j) {
                        double pg = 0.0;
                        const double* rg = ref_grad + (q * nd + j) * ref_dim;
                        for (int a = 0; a < ref_dim; ++a) pg += rg[a] * ij[a * dim + d];
                        sum += pg * xe[j];
                    }
                }
                y[c * np + p] = sum;
            }
        }
    }
}

void integrateCpuH1(const H1QuadratureData& h1, int nc, const int* ch,
                    const double* f, double* z) {
    const int ne = h1.elements(), nd = h1.dofsPerElement(), nq = h1.pointsPerElement();
    const int np = ne * nq, dim = h1.dimension(), ref_dim = h1.refDimension();
    const bool affine = h1.isAffine();
    const double* inv_j = h1.hasGradients() ? h1.invJacobian().HostRead() : nullptr;
    const double* weights = h1.weights().HostRead();

    if (h1.isTensor() && dim == 2) {
        const int nd1 = h1.dofs1D(), nq1 = h1.points1D();
        const int* l2n = h1.lexToNative().data();
        const double* B = h1.shape1D().data();
        const double* G = h1.grad1D().data();
        bool need_val = false, need_grad = false;
        for (int c = 0; c < nc; ++c) {
            if (ch[c] < 0) need_val = true;
            else need_grad = true;
        }
        double rv[16 * 16], rgx[16 * 16], rgy[16 * 16];
        double s0[8 * 16], s1[8 * 16];
        for (int e = 0; e < ne; ++e) {
            for (int q = 0; q < nq; ++q) {
                const int p = e * nq + q;
                const double w = weights[p];
                double fv = 0.0, fg[2] = {0.0, 0.0};
                for (int c = 0; c < nc; ++c) {
                    const double v = f[c * np + p];
                    if (ch[c] < 0) fv += v;
                    else fg[ch[c]] += v;
                }
                if (need_val) rv[q] = w * fv;
                if (need_grad) {
                    const double* ij = inv_j + (affine ? e : p) * 4;
                    rgx[q] = w * (ij[0] * fg[0] + ij[1] * fg[1]);
                    rgy[q] = w * (ij[2] * fg[0] + ij[3] * fg[1]);
                }
            }
            for (int iy = 0; iy < nd1; ++iy) {
                for (int qx = 0; qx < nq1; ++qx) {
                    double v0 = 0.0, v1 = 0.0;
                    for (int qy = 0; qy < nq1; ++qy) {
                        const int q = qy * nq1 + qx;
                        const double by = B[qy * nd1 + iy];
                        if (need_val) v0 += by * rv[q];
                        if (need_grad) {
                            v0 += G[qy * nd1 + iy] * rgy[q];
                            v1 += by * rgx[q];
                        }
                    }
                    s0[iy * nq1 + qx] = v0;
                    if (need_grad) s1[iy * nq1 + qx] = v1;
                }
            }
            double* ze = z + e * nd;
            for (int iy = 0; iy < nd1; ++iy) {
                const double* r0 = s0 + iy * nq1;
                const double* r1 = s1 + iy * nq1;
                for (int ix = 0; ix < nd1; ++ix) {
                    double sum = 0.0;
                    for (int qx = 0; qx < nq1; ++qx) {
                        sum += B[qx * nd1 + ix] * r0[qx];
                        if (need_grad) sum += G[qx * nd1 + ix] * r1[qx];
                    }
                    ze[l2n[iy * nd1 + ix]] = sum;
                }
            }
        }
        return;
    }

    const double* shape = h1.shape().HostRead();
    const double* ref_grad = h1.hasGradients() ? h1.refGradient().HostRead() : nullptr;
    for (int e = 0; e < ne; ++e) {
        double* ze = z + e * nd;
        std::fill_n(ze, nd, 0.0);
        for (int q = 0; q < nq; ++q) {
            const int p = e * nq + q;
            const double w = weights[p];
            const double* ij = inv_j ? inv_j + (affine ? e : p) * ref_dim * dim : nullptr;
            for (int c = 0; c < nc; ++c) {
                const int d = ch[c];
                const double wf = w * f[c * np + p];
                if (d < 0) {
                    const double* s = shape + q * nd;
                    for (int j = 0; j < nd; ++j) ze[j] += wf * s[j];
                } else {
                    for (int j = 0; j < nd; ++j) {
                        double pg = 0.0;
                        const double* rg = ref_grad + (q * nd + j) * ref_dim;
                        for (int a = 0; a < ref_dim; ++a) pg += rg[a] * ij[a * dim + d];
                        ze[j] += wf * pg;
                    }
                }
            }
        }
    }
}
} // namespace

// The channel view owns only its mapping and execution scratch. The immutable
// reference shapes and physical geometry belong to H1QuadratureData.
void VolumeQuadrature::interpolateH1(const mfem::Vector& state, mfem::Vector& values) const {
    if (prolongation_) {
        prolongation_->Mult(state, local_);
        h1_->restriction().Mult(local_, element_);
    } else h1_->restriction().Mult(state, element_);
    const int nd = nd_, nq = nq_, nc = channels(), np = points();
    const int dim = h1_->dimension(), ref_dim = h1_->refDimension();
    values.SetSize(np * nc); values.UseDevice(true);
    if (!mfem::Device::Allows(mfem::Backend::CUDA_MASK)) {
        interpolateCpuH1(*h1_, nc, channel_indices_.HostRead(), element_.HostRead(), values.HostWrite());
        return;
    }
    const auto* x = element_.Read(); const auto* shape = h1_->shape().Read();
    const auto* ref_grad = (h1_->hasGradients() ? h1_->refGradient().Read() : nullptr);
    const auto* inv_jac = (h1_->hasGradients() ? h1_->invJacobian().Read() : nullptr);
    const auto* channel = channel_indices_.Read();
    auto* y = values.Write();
    interpolateChannels(nd, nq, nc, np, dim, ref_dim, h1_->isAffine(), x, shape, ref_grad, inv_jac, channel, y);
}
void VolumeQuadrature::integrateH1(const mfem::Vector& values, mfem::Vector& result) const {
    const int nd = nd_, nq = nq_, nc = channels(), np = points();
    const int dim = h1_->dimension(), ref_dim = h1_->refDimension();
    if (!mfem::Device::Allows(mfem::Backend::CUDA_MASK)) {
        integrateCpuH1(*h1_, nc, channel_indices_.HostRead(), values.HostRead(), element_.HostWrite());
    } else {
        const auto* f = values.Read(); const auto* shape = h1_->shape().Read();
        const auto* ref_grad = (h1_->hasGradients() ? h1_->refGradient().Read() : nullptr);
        const auto* inv_jac = (h1_->hasGradients() ? h1_->invJacobian().Read() : nullptr);
        const auto* weights = h1_->weights().Read();
        const auto* channel = channel_indices_.Read(); auto* z = element_.Write();
        integrateChannels(ne_, nd, nq, nc, np, dim, ref_dim, h1_->isAffine(), f, shape, ref_grad, inv_jac, weights, channel, z);
    }
    result.SetSize(space_.GetTrueVSize()); result.UseDevice(true);
    if (prolongation_) {
        h1_->restriction().MultTranspose(element_, local_);
        prolongation_->MultTranspose(local_, result);
    } else h1_->restriction().MultTranspose(element_, result);
}
const mfem::Vector& VolumeQuadrature::basis() const {
    if (!h1_ || basis_.Size()) return basis_;
    basis_.SetSize(points() * nd_ * channels()); auto* b = basis_.HostWrite();
    const auto* s = h1_->shape().HostRead();
    const auto* rg = (h1_->hasGradients() ? h1_->refGradient().HostRead() : nullptr);
    const auto* ij = (h1_->hasGradients() ? h1_->invJacobian().HostRead() : nullptr);
    const auto* channel = channel_indices_.HostRead();
    const int dim = h1_->dimension(), ref_dim = h1_->refDimension();
    const bool affine = h1_->isAffine();
    for (int p = 0; p < points(); ++p) {
        const int e = p / nq_, q = p % nq_;
        const int jidx = (affine ? e : p) * ref_dim * dim;
        for (int c = 0; c < channels(); ++c) {
            const int d = channel[c];
            for (int j = 0; j < nd_; ++j) {
                double val = 0.0;
                if (d < 0) val = s[q * nd_ + j];
                else for (int a = 0; a < ref_dim; ++a) val += rg[(q * nd_ + j) * ref_dim + a] * ij[jidx + a * dim + d];
                b[(p * channels() + c) * nd_ + j] = val;
            }
        }
    }
    return basis_;
}
} // namespace Nexus
