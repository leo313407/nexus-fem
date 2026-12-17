#include "discrete_plan_impl.hpp"
#include <array>
#include <chrono>
#include <cstring>
#include <map>
#include <utility>

namespace Nexus {
namespace TiledDetail {

constexpr int kTileElements = 64;
constexpr int kMax1DDofs = 8;
constexpr int kMax1DPoints = 16;

struct InputSlotSpec {
    int field = -1;
    EvaluationChannel channel = EvaluationChannel::Value;
    int component = 0;
    bool operator==(const InputSlotSpec& o) const {
        return field == o.field && channel == o.channel && component == o.component;
    }
};

struct OutputSlotSpec {
    int row = -1;
    EvaluationChannel channel = EvaluationChannel::Value;
    int component = 0;
    bool operator==(const OutputSlotSpec& o) const {
        return row == o.row && channel == o.channel && component == o.component;
    }
};

struct FieldBuffer {
    int field = -1;
    const mfem::Operator* prolongation = nullptr;
    const H1QuadratureData* h1 = nullptr;
    const VolumeQuadrature* non_h1_vq = nullptr;
    bool is_input = false;
    bool is_output = false;
    int nd = 0;
    mfem::Vector local_in, local_out, true_out;
    mfem::Vector edof_in, edof_out;
};

struct InputFieldOp {
    int buffer_idx = -1;
    const H1QuadratureData* h1 = nullptr;
    int val_slot = -1;
    int grad_slots[3] = {-1, -1, -1};
    // Non-H1 fallback views: (vq, list of (in_slot, vq_channel_idx))
    struct View {
        const VolumeQuadrature* vq = nullptr;
        std::vector<std::pair<int, int>> slot_channels;
    };
    std::vector<View> views;
};

struct OutputFieldOp {
    int buffer_idx = -1;
    const H1QuadratureData* h1 = nullptr;
    int val_slot = -1;
    int grad_slots[3] = {-1, -1, -1};
    bool integrate_val = false;
    bool integrate_grad[3] = {false, false, false};
    struct View {
        const VolumeQuadrature* vq = nullptr;
        std::vector<std::pair<int, int>> slot_channels;
    };
    std::vector<View> views;
};

struct StabOp {
    int stab_idx = -1;
    int dim = 0;
    int val_slot = -1;
    int grad_slots[3] = {-1, -1, -1};
};

struct LocalProbe {
    int local_idx = -1;
    // (in_slot, read indices c inside l.binding->spec.reads)
    std::vector<std::pair<int, std::vector<int>>> active_slot_reads;
    // (test channel t, out_slot)
    std::vector<std::pair<int, int>> test_slots;
};

struct TangentEntry {
    int out_slot = -1;
    int in_slot = -1;
    bool is_constant = false;
    bool first_write = false;
    double constant_value = 0.0;
    int coeff_idx = -1;
};

struct RuleBatch {
    const mfem::IntegrationRule* rule = nullptr;
    int ne = 0;
    int nq = 0;
    int np = 0;
    std::vector<int> local_members;
    std::vector<int> stab_members;
    std::vector<InputSlotSpec> in_slots;
    std::vector<OutputSlotSpec> out_slots;
    std::vector<InputFieldOp> in_fields;
    std::vector<OutputFieldOp> out_fields;
    std::vector<StabOp> stabs;
    std::vector<LocalProbe> probes;
    std::vector<std::vector<double>> coeff_pool;
    std::vector<int> zero_out_slots;
    std::vector<TangentEntry> tangent_entries;
};

int findOrAddInSlot(std::vector<InputSlotSpec>& slots, int field, EvaluationChannel ch, int comp) {
    InputSlotSpec key{field, ch, comp};
    for (int i = 0; i < static_cast<int>(slots.size()); ++i)
        if (slots[i] == key) return i;
    slots.push_back(key);
    return static_cast<int>(slots.size()) - 1;
}

int findOrAddOutSlot(std::vector<OutputSlotSpec>& slots, int row, EvaluationChannel ch, int comp) {
    OutputSlotSpec key{row, ch, comp};
    for (int i = 0; i < static_cast<int>(slots.size()); ++i)
        if (slots[i] == key) return i;
    slots.push_back(key);
    return static_cast<int>(slots.size()) - 1;
}

void interpolateTileH1(const H1QuadratureData& h1, int e0, int nb, int np_tile,
                       const double* edof_in, int val_slot, const int grad_slots[3],
                       double* in_tile) {
    const int nd = h1.dofsPerElement(), nq = h1.pointsPerElement();
    const int dim = h1.dimension(), ref_dim = h1.refDimension();
    const bool affine = h1.isAffine();
    const bool need_val = val_slot >= 0;
    const bool need_grad = grad_slots[0] >= 0 || grad_slots[1] >= 0 || grad_slots[2] >= 0;
    const double* inv_j = need_grad ? h1.invJacobian().HostRead() : nullptr;

    if (h1.isTensor() && dim == 2 && h1.dofs1D() <= kMax1DDofs && h1.points1D() <= kMax1DPoints) {
        const int nd1 = h1.dofs1D(), nq1 = h1.points1D();
        const int* l2n = h1.lexToNative().data();
        const double* B = h1.shape1D().data();
        const double* G = h1.grad1D().data();
        double tv[kMax1DDofs * kMax1DPoints], tg[kMax1DDofs * kMax1DPoints];
        double u_lex[kMax1DDofs * kMax1DDofs];
        double* y_val = need_val ? in_tile + val_slot * np_tile : nullptr;
        double* y_gx = grad_slots[0] >= 0 ? in_tile + grad_slots[0] * np_tile : nullptr;
        double* y_gy = grad_slots[1] >= 0 ? in_tile + grad_slots[1] * np_tile : nullptr;
        for (int el = 0; el < nb; ++el) {
            const int e = e0 + el;
            const double* xe = edof_in + e * nd;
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
                    const int pt = el * nq + q;
                    double val = 0.0, rx = 0.0, ry = 0.0;
                    for (int iy = 0; iy < nd1; ++iy) {
                        const double v = tv[iy * nq1 + qx];
                        if (need_val) val += by[iy] * v;
                        if (need_grad) {
                            rx += by[iy] * tg[iy * nq1 + qx];
                            ry += gy[iy] * v;
                        }
                    }
                    if (y_val) y_val[pt] = val;
                    if (need_grad) {
                        const int p = e * nq + q;
                        const double* ij = inv_j + (affine ? e : p) * 4;
                        if (y_gx) y_gx[pt] = rx * ij[0] + ry * ij[2];
                        if (y_gy) y_gy[pt] = rx * ij[1] + ry * ij[3];
                    }
                }
            }
        }
        return;
    }

    if (h1.isTensor() && dim == 3 && h1.dofs1D() <= kMax1DDofs && h1.points1D() <= kMax1DPoints) {
        const int nd1 = h1.dofs1D(), nq1 = h1.points1D();
        const int* l2n = h1.lexToNative().data();
        const double* B = h1.shape1D().data();
        const double* G = h1.grad1D().data();
        double t1v[kMax1DDofs * kMax1DDofs * kMax1DPoints];
        double t1g[kMax1DDofs * kMax1DDofs * kMax1DPoints];
        double t2vv[kMax1DDofs * kMax1DPoints * kMax1DPoints];
        double t2gv[kMax1DDofs * kMax1DPoints * kMax1DPoints];
        double t2vg[kMax1DDofs * kMax1DPoints * kMax1DPoints];
        double u_lex[kMax1DDofs * kMax1DDofs * kMax1DDofs];
        double* y_val = need_val ? in_tile + val_slot * np_tile : nullptr;
        double* y_gx = grad_slots[0] >= 0 ? in_tile + grad_slots[0] * np_tile : nullptr;
        double* y_gy = grad_slots[1] >= 0 ? in_tile + grad_slots[1] * np_tile : nullptr;
        double* y_gz = grad_slots[2] >= 0 ? in_tile + grad_slots[2] * np_tile : nullptr;
        for (int el = 0; el < nb; ++el) {
            const int e = e0 + el;
            const double* xe = edof_in + e * nd;
            for (int i = 0; i < nd; ++i) u_lex[i] = xe[l2n[i]];
            for (int iz = 0; iz < nd1; ++iz) {
                for (int iy = 0; iy < nd1; ++iy) {
                    const double* uzy = u_lex + (iz * nd1 + iy) * nd1;
                    for (int qx = 0; qx < nq1; ++qx) {
                        const double* bx = B + qx * nd1;
                        const double* gx = G + qx * nd1;
                        double sv = 0.0, sg = 0.0;
                        for (int ix = 0; ix < nd1; ++ix) {
                            sv += bx[ix] * uzy[ix];
                            if (need_grad) sg += gx[ix] * uzy[ix];
                        }
                        t1v[(iz * nd1 + iy) * nq1 + qx] = sv;
                        if (need_grad) t1g[(iz * nd1 + iy) * nq1 + qx] = sg;
                    }
                }
            }
            for (int iz = 0; iz < nd1; ++iz) {
                for (int qy = 0; qy < nq1; ++qy) {
                    const double* by = B + qy * nd1;
                    const double* gy = G + qy * nd1;
                    for (int qx = 0; qx < nq1; ++qx) {
                        double vv = 0.0, gv = 0.0, vg = 0.0;
                        for (int iy = 0; iy < nd1; ++iy) {
                            const double tv = t1v[(iz * nd1 + iy) * nq1 + qx];
                            vv += by[iy] * tv;
                            if (need_grad) {
                                gv += by[iy] * t1g[(iz * nd1 + iy) * nq1 + qx];
                                vg += gy[iy] * tv;
                            }
                        }
                        t2vv[(iz * nq1 + qy) * nq1 + qx] = vv;
                        if (need_grad) {
                            t2gv[(iz * nq1 + qy) * nq1 + qx] = gv;
                            t2vg[(iz * nq1 + qy) * nq1 + qx] = vg;
                        }
                    }
                }
            }
            for (int qz = 0; qz < nq1; ++qz) {
                const double* bz = B + qz * nd1;
                const double* gz = G + qz * nd1;
                for (int qy = 0; qy < nq1; ++qy) {
                    for (int qx = 0; qx < nq1; ++qx) {
                        const int q = (qz * nq1 + qy) * nq1 + qx;
                        const int pt = el * nq + q;
                        double val = 0.0, rx = 0.0, ry = 0.0, rz = 0.0;
                        for (int iz = 0; iz < nd1; ++iz) {
                            const int idx = (iz * nq1 + qy) * nq1 + qx;
                            if (need_val) val += bz[iz] * t2vv[idx];
                            if (need_grad) {
                                rx += bz[iz] * t2gv[idx];
                                ry += bz[iz] * t2vg[idx];
                                rz += gz[iz] * t2vv[idx];
                            }
                        }
                        if (y_val) y_val[pt] = val;
                        if (need_grad) {
                            const int p = e * nq + q;
                            const double* ij = inv_j + (affine ? e : p) * 9;
                            if (y_gx) y_gx[pt] = rx * ij[0] + ry * ij[3] + rz * ij[6];
                            if (y_gy) y_gy[pt] = rx * ij[1] + ry * ij[4] + rz * ij[7];
                            if (y_gz) y_gz[pt] = rx * ij[2] + ry * ij[5] + rz * ij[8];
                        }
                    }
                }
            }
        }
        return;
    }

    const double* shape = h1.shape().HostRead();
    const double* ref_grad = need_grad ? h1.refGradient().HostRead() : nullptr;
    for (int el = 0; el < nb; ++el) {
        const int e = e0 + el;
        const double* xe = edof_in + e * nd;
        for (int q = 0; q < nq; ++q) {
            const int pt = el * nq + q;
            const int p = e * nq + q;
            if (need_val) {
                const double* s = shape + q * nd;
                double sum = 0.0;
                for (int j = 0; j < nd; ++j) sum += s[j] * xe[j];
                in_tile[val_slot * np_tile + pt] = sum;
            }
            if (need_grad) {
                double rg_sum[3] = {0.0, 0.0, 0.0};
                for (int j = 0; j < nd; ++j) {
                    const double* rg = ref_grad + (q * nd + j) * ref_dim;
                    const double xj = xe[j];
                    for (int a = 0; a < ref_dim; ++a) rg_sum[a] += rg[a] * xj;
                }
                const double* ij = inv_j + (affine ? e : p) * ref_dim * dim;
                for (int d = 0; d < dim; ++d) {
                    if (grad_slots[d] < 0) continue;
                    double phys = 0.0;
                    for (int a = 0; a < ref_dim; ++a) phys += rg_sum[a] * ij[a * dim + d];
                    in_tile[grad_slots[d] * np_tile + pt] = phys;
                }
            }
        }
    }
}

void integrateTileH1(const H1QuadratureData& h1, int e0, int nb, int np_tile,
                     const double* out_tile, int val_slot, const int grad_slots[3],
                     bool integrate_val, const bool integrate_grad[3], double* edof_out) {
    const int nd = h1.dofsPerElement(), nq = h1.pointsPerElement();
    const int dim = h1.dimension(), ref_dim = h1.refDimension();
    const bool affine = h1.isAffine();
    const bool need_val = integrate_val && val_slot >= 0;
    const bool need_grad = (integrate_grad[0] && grad_slots[0] >= 0) ||
                           (integrate_grad[1] && grad_slots[1] >= 0) ||
                           (integrate_grad[2] && grad_slots[2] >= 0);
    if (!need_val && !need_grad) return;
    const double* inv_j = need_grad ? h1.invJacobian().HostRead() : nullptr;
    const double* weights = h1.weights().HostRead();

    if (h1.isTensor() && dim == 2 && h1.dofs1D() <= kMax1DDofs && h1.points1D() <= kMax1DPoints) {
        const int nd1 = h1.dofs1D(), nq1 = h1.points1D();
        const int* l2n = h1.lexToNative().data();
        const double* B = h1.shape1D().data();
        const double* G = h1.grad1D().data();
        double rv[kMax1DPoints * kMax1DPoints], rgx[kMax1DPoints * kMax1DPoints], rgy[kMax1DPoints * kMax1DPoints];
        double s0[kMax1DDofs * kMax1DPoints], s1[kMax1DDofs * kMax1DPoints];
        const double* f_val = need_val ? out_tile + val_slot * np_tile : nullptr;
        const double* f_gx = (integrate_grad[0] && grad_slots[0] >= 0) ? out_tile + grad_slots[0] * np_tile : nullptr;
        const double* f_gy = (integrate_grad[1] && grad_slots[1] >= 0) ? out_tile + grad_slots[1] * np_tile : nullptr;
        for (int el = 0; el < nb; ++el) {
            const int e = e0 + el;
            for (int q = 0; q < nq; ++q) {
                const int pt = el * nq + q;
                const int p = e * nq + q;
                const double w = weights[p];
                if (need_val) rv[q] = w * f_val[pt];
                if (need_grad) {
                    const double fx = f_gx ? f_gx[pt] : 0.0;
                    const double fy = f_gy ? f_gy[pt] : 0.0;
                    const double* ij = inv_j + (affine ? e : p) * 4;
                    rgx[q] = w * (ij[0] * fx + ij[1] * fy);
                    rgy[q] = w * (ij[2] * fx + ij[3] * fy);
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
            double* ze = edof_out + e * nd;
            for (int iy = 0; iy < nd1; ++iy) {
                const double* r0 = s0 + iy * nq1;
                const double* r1 = s1 + iy * nq1;
                for (int ix = 0; ix < nd1; ++ix) {
                    double sum = 0.0;
                    for (int qx = 0; qx < nq1; ++qx) {
                        sum += B[qx * nd1 + ix] * r0[qx];
                        if (need_grad) sum += G[qx * nd1 + ix] * r1[qx];
                    }
                    ze[l2n[iy * nd1 + ix]] += sum;
                }
            }
        }
        return;
    }

    if (h1.isTensor() && dim == 3 && h1.dofs1D() <= kMax1DDofs && h1.points1D() <= kMax1DPoints) {
        const int nd1 = h1.dofs1D(), nq1 = h1.points1D();
        const int* l2n = h1.lexToNative().data();
        const double* B = h1.shape1D().data();
        const double* G = h1.grad1D().data();
        double rv[kMax1DPoints * kMax1DPoints * kMax1DPoints];
        double rgx[kMax1DPoints * kMax1DPoints * kMax1DPoints];
        double rgy[kMax1DPoints * kMax1DPoints * kMax1DPoints];
        double rgz[kMax1DPoints * kMax1DPoints * kMax1DPoints];
        double s10[kMax1DDofs * kMax1DPoints * kMax1DPoints];
        double s1x[kMax1DDofs * kMax1DPoints * kMax1DPoints];
        double s1y[kMax1DDofs * kMax1DPoints * kMax1DPoints];
        double s20[kMax1DDofs * kMax1DDofs * kMax1DPoints];
        double s2x[kMax1DDofs * kMax1DDofs * kMax1DPoints];
        const double* f_val = need_val ? out_tile + val_slot * np_tile : nullptr;
        const double* f_gx = (integrate_grad[0] && grad_slots[0] >= 0) ? out_tile + grad_slots[0] * np_tile : nullptr;
        const double* f_gy = (integrate_grad[1] && grad_slots[1] >= 0) ? out_tile + grad_slots[1] * np_tile : nullptr;
        const double* f_gz = (integrate_grad[2] && grad_slots[2] >= 0) ? out_tile + grad_slots[2] * np_tile : nullptr;
        for (int el = 0; el < nb; ++el) {
            const int e = e0 + el;
            for (int q = 0; q < nq; ++q) {
                const int pt = el * nq + q;
                const int p = e * nq + q;
                const double w = weights[p];
                if (need_val) rv[q] = w * f_val[pt];
                if (need_grad) {
                    const double fx = f_gx ? f_gx[pt] : 0.0;
                    const double fy = f_gy ? f_gy[pt] : 0.0;
                    const double fz = f_gz ? f_gz[pt] : 0.0;
                    const double* ij = inv_j + (affine ? e : p) * 9;
                    rgx[q] = w * (ij[0] * fx + ij[1] * fy + ij[2] * fz);
                    rgy[q] = w * (ij[3] * fx + ij[4] * fy + ij[5] * fz);
                    rgz[q] = w * (ij[6] * fx + ij[7] * fy + ij[8] * fz);
                }
            }
            for (int iz = 0; iz < nd1; ++iz) {
                for (int qy = 0; qy < nq1; ++qy) {
                    for (int qx = 0; qx < nq1; ++qx) {
                        double v0 = 0.0, vx = 0.0, vy = 0.0;
                        for (int qz = 0; qz < nq1; ++qz) {
                            const int q = (qz * nq1 + qy) * nq1 + qx;
                            const double bz = B[qz * nd1 + iz];
                            if (need_val) v0 += bz * rv[q];
                            if (need_grad) {
                                v0 += G[qz * nd1 + iz] * rgz[q];
                                vx += bz * rgx[q];
                                vy += bz * rgy[q];
                            }
                        }
                        const int idx = (iz * nq1 + qy) * nq1 + qx;
                        s10[idx] = v0;
                        if (need_grad) { s1x[idx] = vx; s1y[idx] = vy; }
                    }
                }
            }
            for (int iz = 0; iz < nd1; ++iz) {
                for (int iy = 0; iy < nd1; ++iy) {
                    for (int qx = 0; qx < nq1; ++qx) {
                        double v0 = 0.0, vx = 0.0;
                        for (int qy = 0; qy < nq1; ++qy) {
                            const int idx = (iz * nq1 + qy) * nq1 + qx;
                            const double by = B[qy * nd1 + iy];
                            v0 += by * s10[idx];
                            if (need_grad) {
                                v0 += G[qy * nd1 + iy] * s1y[idx];
                                vx += by * s1x[idx];
                            }
                        }
                        const int idx2 = (iz * nd1 + iy) * nq1 + qx;
                        s20[idx2] = v0;
                        if (need_grad) s2x[idx2] = vx;
                    }
                }
            }
            double* ze = edof_out + e * nd;
            for (int iz = 0; iz < nd1; ++iz) {
                for (int iy = 0; iy < nd1; ++iy) {
                    const double* r0 = s20 + (iz * nd1 + iy) * nq1;
                    const double* rx = s2x + (iz * nd1 + iy) * nq1;
                    for (int ix = 0; ix < nd1; ++ix) {
                        double sum = 0.0;
                        for (int qx = 0; qx < nq1; ++qx) {
                            sum += B[qx * nd1 + ix] * r0[qx];
                            if (need_grad) sum += G[qx * nd1 + ix] * rx[qx];
                        }
                        ze[l2n[(iz * nd1 + iy) * nd1 + ix]] += sum;
                    }
                }
            }
        }
        return;
    }

    const double* shape = h1.shape().HostRead();
    const double* ref_grad = need_grad ? h1.refGradient().HostRead() : nullptr;
    for (int el = 0; el < nb; ++el) {
        const int e = e0 + el;
        double* ze = edof_out + e * nd;
        for (int q = 0; q < nq; ++q) {
            const int pt = el * nq + q;
            const int p = e * nq + q;
            const double w = weights[p];
            if (need_val) {
                const double wf = w * out_tile[val_slot * np_tile + pt];
                const double* s = shape + q * nd;
                for (int j = 0; j < nd; ++j) ze[j] += wf * s[j];
            }
            if (need_grad) {
                const double* ij = inv_j + (affine ? e : p) * ref_dim * dim;
                double r_flux[3] = {0.0, 0.0, 0.0};
                for (int d = 0; d < dim; ++d) {
                    if (!integrate_grad[d] || grad_slots[d] < 0) continue;
                    const double wf = w * out_tile[grad_slots[d] * np_tile + pt];
                    for (int a = 0; a < ref_dim; ++a) r_flux[a] += ij[a * dim + d] * wf;
                }
                for (int j = 0; j < nd; ++j) {
                    const double* rg = ref_grad + (q * nd + j) * ref_dim;
                    double dot = 0.0;
                    for (int a = 0; a < ref_dim; ++a) dot += rg[a] * r_flux[a];
                    ze[j] += dot;
                }
            }
        }
    }
}

void interpolateTileNonH1(const VolumeQuadrature& vq, int e0, int nb, int np_tile,
                          const double* local_x,
                          const std::vector<std::pair<int, int>>& slot_channels,
                          double* in_tile) {
    const int nd = vq.dofsPerElement(), nq = vq.pointsPerElement(), nc = vq.channels();
    const int* dofs = vq.dofs().HostRead();
    const double* basis = vq.basis().HostRead();
    if (nd == 1 && slot_channels.size() == 1) {
        const int c = slot_channels[0].second;
        double* dst = in_tile + slot_channels[0].first * np_tile;
        for (int el = 0; el < nb; ++el) {
            const int e = e0 + el;
            const int d = dofs[e];
            const double x0 = d >= 0 ? local_x[d] : -local_x[-1 - d];
            for (int q = 0; q < nq; ++q) {
                const int p = e * nq + q;
                dst[el * nq + q] = basis[p * nc + c] * x0;
            }
        }
        return;
    }
    double xe[64];
    std::vector<double> xe_dyn;
    double* x_buf = nd <= 64 ? xe : (xe_dyn.resize(nd), xe_dyn.data());
    for (int el = 0; el < nb; ++el) {
        const int e = e0 + el;
        for (int j = 0; j < nd; ++j) {
            const int d = dofs[e * nd + j];
            x_buf[j] = d >= 0 ? local_x[d] : -local_x[-1 - d];
        }
        for (int q = 0; q < nq; ++q) {
            const int p = e * nq + q;
            const int pt = el * nq + q;
            for (const auto& sc : slot_channels) {
                const double* b = basis + (p * nc + sc.second) * nd;
                double sum = 0.0;
                for (int j = 0; j < nd; ++j) sum += b[j] * x_buf[j];
                in_tile[sc.first * np_tile + pt] = sum;
            }
        }
    }
}

void integrateTileNonH1(const VolumeQuadrature& vq, int e0, int nb, int np_tile,
                        const double* out_tile,
                        const std::vector<std::pair<int, int>>& slot_channels,
                        double* edof_out) {
    const int nd = vq.dofsPerElement(), nq = vq.pointsPerElement(), nc = vq.channels();
    const double* basis = vq.basis().HostRead();
    const double* weights = vq.weights().HostRead();
    if (nd == 1 && slot_channels.size() == 1) {
        const int c = slot_channels[0].second;
        const double* src = out_tile + slot_channels[0].first * np_tile;
        for (int el = 0; el < nb; ++el) {
            const int e = e0 + el;
            double sum = 0.0;
            for (int q = 0; q < nq; ++q) {
                const int p = e * nq + q;
                sum += weights[p] * basis[p * nc + c] * src[el * nq + q];
            }
            edof_out[e] += sum;
        }
        return;
    }
    for (int el = 0; el < nb; ++el) {
        const int e = e0 + el;
        double* ze = edof_out + e * nd;
        for (int q = 0; q < nq; ++q) {
            const int p = e * nq + q;
            const int pt = el * nq + q;
            const double w = weights[p];
            for (const auto& sc : slot_channels) {
                const double wf = w * out_tile[sc.first * np_tile + pt];
                const double* b = basis + (p * nc + sc.second) * nd;
                for (int j = 0; j < nd; ++j) ze[j] += wf * b[j];
            }
        }
    }
}

} // namespace TiledDetail

struct DiscretePlan::Impl::CpuTiledPlan {
    std::vector<TiledDetail::FieldBuffer> buffers;
    std::vector<int> field_to_buffer;
    std::vector<TiledDetail::RuleBatch> batches;
    std::vector<double> in_tile;
    std::vector<double> out_tile;
    std::vector<double> stab_strong;
    bool tangent_valid = false;
    double cached_time_scale = 0.0;
};

DiscretePlan::Impl::~Impl() = default;

void DiscretePlan::Impl::invalidateCpuTiledTangents() {
    if (cpu_tiled_) cpu_tiled_->tangent_valid = false;
}

void DiscretePlan::Impl::compileCpuTiledPlan() {
    cpu_tiled_.reset();
    if (runtime_.usesDevice()) return;
    bool has_volume = false;
    for (const auto& l : local_) {
        if (!l.binding->spec.boundary) { has_volume = true; break; }
    }
    if (!has_volume) return;

    auto tiled = std::make_unique<CpuTiledPlan>();
    const int nfields = layout_.blocks();
    tiled->field_to_buffer.assign(nfields, -1);

    auto getBuffer = [&](int f) -> int {
        int idx = tiled->field_to_buffer[f];
        if (idx >= 0) return idx;
        idx = static_cast<int>(tiled->buffers.size());
        tiled->field_to_buffer[f] = idx;
        TiledDetail::FieldBuffer fb;
        fb.field = f;
        fb.prolongation = fields_[f]->space().GetProlongationMatrix();
        fb.local_in.SetSize(fields_[f]->space().GetVSize());
        fb.local_out.SetSize(fields_[f]->space().GetVSize());
        fb.true_out.SetSize(fields_[f]->space().GetTrueVSize());
        tiled->buffers.push_back(std::move(fb));
        return idx;
    };

    std::vector<int> volume_locals;
    for (int i = 0; i < static_cast<int>(local_.size()); ++i) {
        if (!local_[i].binding->spec.boundary) volume_locals.push_back(i);
    }

    int max_in_slots = 1, max_out_slots = 1, max_nq = 1;
    for (int idx : volume_locals) {
        const auto* rule = local_[idx].binding->rule;
        TiledDetail::RuleBatch* batch = nullptr;
        for (auto& b : tiled->batches) {
            if (b.rule == rule) { batch = &b; break; }
        }
        if (!batch) {
            tiled->batches.emplace_back();
            batch = &tiled->batches.back();
            batch->rule = rule;
            batch->ne = local_[idx].binding->test->elements();
            batch->nq = local_[idx].binding->test->pointsPerElement();
            batch->np = local_[idx].binding->test->points();
            max_nq = std::max(max_nq, batch->nq);
        }
        batch->local_members.push_back(idx);
    }
    for (int s_idx = 0; s_idx < static_cast<int>(stabilized_.size()); ++s_idx) {
        const auto& st = stabilized_[s_idx];
        for (auto& b : tiled->batches) {
            if (b.rule == st.rule) { b.stab_members.push_back(s_idx); break; }
        }
    }

    for (auto& batch : tiled->batches) {
        // 1. Collect input and output slots, plus probes.
        for (int l_idx : batch.local_members) {
            const auto& b = *local_[l_idx].binding;
            TiledDetail::LocalProbe probe;
            probe.local_idx = l_idx;
            std::map<int, std::vector<int>> slot_reads;
            for (int c = 0; c < static_cast<int>(b.spec.reads.size()); ++c) {
                const auto& r = b.spec.reads[c];
                const int src = b.source_indices[c];
                if (src < 0 || r.level != StateLevel::Current) continue;
                const int slot = TiledDetail::findOrAddInSlot(batch.in_slots, src, r.channel, r.component);
                slot_reads[slot].push_back(c);
            }
            for (auto& kv : slot_reads) probe.active_slot_reads.push_back(std::move(kv));
            for (int t = 0; t < static_cast<int>(b.spec.tests.size()); ++t) {
                const auto& tc = b.spec.tests[t];
                const int slot = TiledDetail::findOrAddOutSlot(batch.out_slots, b.row, tc.channel, tc.component);
                probe.test_slots.emplace_back(t, slot);
            }
            batch.probes.push_back(std::move(probe));
        }
        for (int s_idx : batch.stab_members) {
            const auto& st = stabilized_[s_idx];
            TiledDetail::StabOp sop;
            sop.stab_idx = s_idx;
            sop.dim = st.dim;
            sop.val_slot = TiledDetail::findOrAddOutSlot(batch.out_slots, st.row, EvaluationChannel::Value, 0);
            for (int d = 0; d < st.dim; ++d) {
                sop.grad_slots[d] = TiledDetail::findOrAddOutSlot(batch.out_slots, st.row, EvaluationChannel::Gradient, d);
            }
            batch.stabs.push_back(sop);
        }

        // 2. Build per-field InputFieldOp.
        for (int s = 0; s < static_cast<int>(batch.in_slots.size()); ++s) {
            const auto& spec = batch.in_slots[s];
            const int buf_idx = getBuffer(spec.field);
            tiled->buffers[buf_idx].is_input = true;
            TiledDetail::InputFieldOp* fop = nullptr;
            for (auto& cand : batch.in_fields) {
                if (cand.buffer_idx == buf_idx) { fop = &cand; break; }
            }
            if (!fop) {
                batch.in_fields.emplace_back();
                fop = &batch.in_fields.back();
                fop->buffer_idx = buf_idx;
            }
            const VolumeQuadrature* found_vq = nullptr;
            int found_ch = -1;
            for (int l_idx : batch.local_members) {
                const auto& b = *local_[l_idx].binding;
                for (int c = 0; c < static_cast<int>(b.spec.reads.size()); ++c) {
                    const auto& r = b.spec.reads[c];
                    if (b.source_indices[c] == spec.field && r.level == StateLevel::Current &&
                        r.channel == spec.channel && r.component == spec.component) {
                        found_vq = b.inputs[c];
                        found_ch = b.input_channels[c];
                        break;
                    }
                }
                if (found_vq) break;
            }
            if (found_vq && found_vq->sharedData()) {
                const auto* h1 = found_vq->sharedData();
                if (!fop->h1 || (h1->hasGradients() && !fop->h1->hasGradients())) fop->h1 = h1;
                if (!tiled->buffers[buf_idx].h1 || (h1->hasGradients() && !tiled->buffers[buf_idx].h1->hasGradients())) {
                    tiled->buffers[buf_idx].h1 = h1;
                    tiled->buffers[buf_idx].nd = h1->dofsPerElement();
                }
                if (spec.channel == EvaluationChannel::Value) fop->val_slot = s;
                else if (spec.channel == EvaluationChannel::Gradient) fop->grad_slots[spec.component] = s;
            } else if (found_vq) {
                if (!tiled->buffers[buf_idx].non_h1_vq) {
                    tiled->buffers[buf_idx].non_h1_vq = found_vq;
                    tiled->buffers[buf_idx].nd = found_vq->dofsPerElement();
                }
                TiledDetail::InputFieldOp::View* view = nullptr;
                for (auto& v : fop->views) if (v.vq == found_vq) { view = &v; break; }
                if (!view) { fop->views.push_back({found_vq, {}}); view = &fop->views.back(); }
                view->slot_channels.emplace_back(s, found_ch);
            }
        }

        // 3. Build per-field OutputFieldOp.
        for (int s = 0; s < static_cast<int>(batch.out_slots.size()); ++s) {
            const auto& spec = batch.out_slots[s];
            const int buf_idx = getBuffer(spec.row);
            tiled->buffers[buf_idx].is_output = true;
            TiledDetail::OutputFieldOp* fop = nullptr;
            for (auto& cand : batch.out_fields) {
                if (cand.buffer_idx == buf_idx) { fop = &cand; break; }
            }
            if (!fop) {
                batch.out_fields.emplace_back();
                fop = &batch.out_fields.back();
                fop->buffer_idx = buf_idx;
            }
            const VolumeQuadrature* found_vq = nullptr;
            int found_ch = -1;
            bool tested_by_local = false;
            for (int l_idx : batch.local_members) {
                const auto& b = *local_[l_idx].binding;
                if (b.row != spec.row) continue;
                for (int t = 0; t < static_cast<int>(b.spec.tests.size()); ++t) {
                    if (b.spec.tests[t].channel == spec.channel && b.spec.tests[t].component == spec.component) {
                        found_vq = b.test;
                        found_ch = t;
                        tested_by_local = true;
                        break;
                    }
                }
                if (found_vq) break;
            }
            bool tested_by_stab = false;
            const VolumeQuadrature* stab_vq = nullptr;
            for (int s_idx : batch.stab_members) {
                const auto& st = stabilized_[s_idx];
                if (st.row == spec.row) {
                    stab_vq = st.test;
                    if (spec.channel == EvaluationChannel::Gradient) tested_by_stab = true;
                }
            }
            if (stab_vq && stab_vq->sharedData()) {
                const auto* h1 = stab_vq->sharedData();
                if (!fop->h1 || (h1->hasGradients() && !fop->h1->hasGradients())) fop->h1 = h1;
                if (!tiled->buffers[buf_idx].h1 || (h1->hasGradients() && !tiled->buffers[buf_idx].h1->hasGradients())) {
                    tiled->buffers[buf_idx].h1 = h1;
                    tiled->buffers[buf_idx].nd = h1->dofsPerElement();
                }
            }
            const VolumeQuadrature* vq = found_vq ? found_vq : stab_vq;
            if (vq && vq->sharedData()) {
                const auto* h1 = vq->sharedData();
                if (!fop->h1 || (h1->hasGradients() && !fop->h1->hasGradients())) fop->h1 = h1;
                if (!tiled->buffers[buf_idx].h1 || (h1->hasGradients() && !tiled->buffers[buf_idx].h1->hasGradients())) {
                    tiled->buffers[buf_idx].h1 = h1;
                    tiled->buffers[buf_idx].nd = h1->dofsPerElement();
                }
                if (spec.channel == EvaluationChannel::Value) {
                    fop->val_slot = s;
                    fop->integrate_val = fop->integrate_val || tested_by_local;
                } else if (spec.channel == EvaluationChannel::Gradient) {
                    fop->grad_slots[spec.component] = s;
                    fop->integrate_grad[spec.component] = fop->integrate_grad[spec.component] || tested_by_local || tested_by_stab;
                }
            } else if (vq) {
                if (found_ch < 0) {
                    const auto& specs = vq->channelsSpec();
                    for (int idx = 0; idx < static_cast<int>(specs.size()); ++idx) {
                        if (specs[idx].channel == spec.channel && specs[idx].component == spec.component) {
                            found_ch = idx;
                            break;
                        }
                    }
                }
                if (found_ch >= 0) {
                    if (!tiled->buffers[buf_idx].non_h1_vq) {
                        tiled->buffers[buf_idx].non_h1_vq = vq;
                        tiled->buffers[buf_idx].nd = vq->dofsPerElement();
                    }
                    TiledDetail::OutputFieldOp::View* view = nullptr;
                    for (auto& v : fop->views) if (v.vq == vq) { view = &v; break; }
                    if (!view) { fop->views.push_back({vq, {}}); view = &fop->views.back(); }
                    view->slot_channels.emplace_back(s, found_ch);
                }
            }
        }
        max_in_slots = std::max(max_in_slots, static_cast<int>(batch.in_slots.size()));
        max_out_slots = std::max(max_out_slots, static_cast<int>(batch.out_slots.size()));
    }

    for (auto& fb : tiled->buffers) {
        const int ne = fields_[fb.field]->space().GetNE();
        if (fb.is_input && fb.h1) fb.edof_in.SetSize(ne * fb.nd);
        if (fb.is_output) fb.edof_out.SetSize(ne * fb.nd);
    }
    tiled->in_tile.resize(static_cast<std::size_t>(max_in_slots) * TiledDetail::kTileElements * max_nq);
    tiled->out_tile.resize(static_cast<std::size_t>(max_out_slots) * TiledDetail::kTileElements * max_nq);
    tiled->stab_strong.resize(max_nq);
    cpu_tiled_ = std::move(tiled);
}

void DiscretePlan::Impl::applyCpuTiledAction(const mfem::Vector& direction, mfem::Vector& value) {
    auto& tiled = *cpu_tiled_;
    const bool profile_on = Performance::enabled() && !Performance::suspended();
    using Clock = std::chrono::steady_clock;

    // Preserve exact material base/revision contract and diagnostics counts on every call.
    for (const auto& batch : tiled.batches) {
        for (int l_idx : batch.local_members) {
            auto& l = local_[l_idx];
            if (!l.state.base_response || l.state.base_revision != l.binding->spec.response->dataRevision())
                throw std::runtime_error("Material/tangent base unavailable or stale; evaluate NewtonBase again");
            if (direction_views_ && l.binding->direct_direction_view) ++calls_["direction_view_hits"];
        }
    }
    for (const auto& g : local_groups_) {
        if (g.members.size() > 1 && !g.members.empty() && !local_[g.members.front()].binding->spec.boundary) {
            ++calls_["local_group_integrations"];
        }
    }

    // Lazily build and cache per-Newton-base point-wise tangent entries.
    if (!tiled.tangent_valid || tiled.cached_time_scale != time_scale_) {
        PerformanceScope build_scope("material.linearization_build");
        for (auto& batch : tiled.batches) {
            batch.tangent_entries.clear();
            batch.coeff_pool.clear();
            batch.zero_out_slots.clear();
            const int np = batch.np;
            const int n_out = static_cast<int>(batch.out_slots.size());
            std::map<std::pair<int, int>, std::vector<double>> accum;
            for (const auto& probe : batch.probes) {
                auto& l = local_[probe.local_idx];
                for (const auto& sr : probe.active_slot_reads) {
                    const int s = sr.first;
                    ownDirection(l);
                    l.state.direction.SetSize(l.state.base_input.Size());
                    l.state.direction.UseDevice(false);
                    l.state.direction = 0.0;
                    double* delta = l.state.direction.HostReadWrite();
                    for (int c : sr.second) {
                        std::fill_n(delta + c * np, np, 1.0);
                    }
                    localDirection(l);
                    restrictRegion(l);
                    const double* output = l.state.output.HostRead();
                    for (const auto& ts : probe.test_slots) {
                        const double* src = output + ts.first * np;
                        bool any_nonzero = false;
                        for (int q = 0; q < np; ++q) {
                            if (src[q] != 0.0) { any_nonzero = true; break; }
                        }
                        if (!any_nonzero) continue;
                        auto& dst = accum[{ts.second, s}];
                        if (dst.empty()) dst.assign(src, src + np);
                        else for (int q = 0; q < np; ++q) dst[q] += src[q];
                    }
                }
            }
            std::vector<bool> out_seen(n_out, false);
            for (auto& item : accum) {
                auto& vec = item.second;
                if (vec.empty()) continue;
                const double v0 = vec[0];
                bool all_zero = (v0 == 0.0);
                bool all_equal = true;
                for (int q = 0; q < np; ++q) {
                    if (vec[q] != 0.0) all_zero = false;
                    if (vec[q] != v0) all_equal = false;
                }
                if (all_zero) continue;
                TiledDetail::TangentEntry entry;
                entry.out_slot = item.first.first;
                entry.in_slot = item.first.second;
                entry.first_write = !out_seen[entry.out_slot];
                out_seen[entry.out_slot] = true;
                if (all_equal) {
                    entry.is_constant = true;
                    entry.constant_value = v0;
                } else {
                    int matched = -1;
                    for (int k = 0; k < static_cast<int>(batch.coeff_pool.size()); ++k) {
                        if (batch.coeff_pool[k][0] == v0 &&
                            std::memcmp(vec.data(), batch.coeff_pool[k].data(),
                                        static_cast<std::size_t>(np) * sizeof(double)) == 0) {
                            matched = k;
                            break;
                        }
                    }
                    if (matched < 0) {
                        matched = static_cast<int>(batch.coeff_pool.size());
                        batch.coeff_pool.push_back(std::move(vec));
                    }
                    entry.coeff_idx = matched;
                }
                batch.tangent_entries.push_back(std::move(entry));
            }
            for (int s = 0; s < n_out; ++s) {
                if (!out_seen[s]) batch.zero_out_slots.push_back(s);
            }
        }
        tiled.tangent_valid = true;
        tiled.cached_time_scale = time_scale_;
    }

    double interp_seconds = 0.0, mat_seconds = 0.0, integ_seconds = 0.0;
    Clock::time_point t0;
    if (profile_on) t0 = Clock::now();

    // 1. Gather true DOFs -> local/element DOFs ONCE per participating field.
    for (auto& fb : tiled.buffers) {
        if (fb.is_input) {
            auto x = block(direction, layout_, fb.field);
            if (fb.h1) {
                if (fb.prolongation) {
                    fb.prolongation->Mult(x, fb.local_in);
                    fb.h1->restriction().Mult(fb.local_in, fb.edof_in);
                } else {
                    fb.h1->restriction().Mult(x, fb.edof_in);
                }
            } else {
                if (fb.prolongation) fb.prolongation->Mult(x, fb.local_in);
                else fb.local_in = x;
            }
        }
        if (fb.is_output) {
            std::fill_n(fb.edof_out.HostWrite(), fb.edof_out.Size(), 0.0);
        }
    }
    if (profile_on) {
        const auto t1 = Clock::now();
        interp_seconds += std::chrono::duration<double>(t1 - t0).count();
    }

    // 2. Cache-blocked element tiling per quadrature rule.
    for (const auto& batch : tiled.batches) {
        const int ne = batch.ne, nq = batch.nq, np = batch.np;
        for (int e0 = 0; e0 < ne; e0 += TiledDetail::kTileElements) {
            const int nb = std::min(TiledDetail::kTileElements, ne - e0);
            const int np_tile = nb * nq;

            // 2a. Tile interpolate
            if (profile_on) t0 = Clock::now();
            for (const auto& fin : batch.in_fields) {
                const auto& fb = tiled.buffers[fin.buffer_idx];
                if (fin.h1) {
                    TiledDetail::interpolateTileH1(*fin.h1, e0, nb, np_tile,
                                                   fb.edof_in.HostRead(), fin.val_slot,
                                                   fin.grad_slots, tiled.in_tile.data());
                } else {
                    const double* lx = fb.local_in.HostRead();
                    for (const auto& v : fin.views) {
                        TiledDetail::interpolateTileNonH1(*v.vq, e0, nb, np_tile, lx,
                                                          v.slot_channels, tiled.in_tile.data());
                    }
                }
            }
            if (profile_on) {
                const auto t1 = Clock::now();
                interp_seconds += std::chrono::duration<double>(t1 - t0).count();
                t0 = t1;
            }

            // 2b. Tile tangent apply (unit-stride FMA in L1/L2)
            const double* __restrict__ in_base = tiled.in_tile.data();
            double* __restrict__ out_base = tiled.out_tile.data();
            for (int zs : batch.zero_out_slots) {
                std::fill_n(out_base + zs * np_tile, np_tile, 0.0);
            }
            for (const auto& entry : batch.tangent_entries) {
                double* __restrict__ dst = out_base + entry.out_slot * np_tile;
                const double* __restrict__ src = in_base + entry.in_slot * np_tile;
                if (entry.is_constant) {
                    const double c = entry.constant_value;
                    if (entry.first_write) {
                        for (int i = 0; i < np_tile; ++i) dst[i] = c * src[i];
                    } else {
                        for (int i = 0; i < np_tile; ++i) dst[i] += c * src[i];
                    }
                } else {
                    const double* __restrict__ coeff = batch.coeff_pool[entry.coeff_idx].data() + e0 * nq;
                    if (entry.first_write) {
                        for (int i = 0; i < np_tile; ++i) dst[i] = coeff[i] * src[i];
                    } else {
                        for (int i = 0; i < np_tile; ++i) dst[i] += coeff[i] * src[i];
                    }
                }
            }

            // 2c. Tile streamline stabilization (merged into same flux output)
            for (const auto& sop : batch.stabs) {
                const auto& st = stabilized_[sop.stab_idx];
                const int dim = sop.dim;
                const double* D = st.derivative.HostRead();
                const double* tau = st.streamline.HostRead();
                const double* val_ptr = out_base + sop.val_slot * np_tile;
                double* flux_ptrs[3] = {
                    sop.grad_slots[0] >= 0 ? out_base + sop.grad_slots[0] * np_tile : nullptr,
                    sop.grad_slots[1] >= 0 ? out_base + sop.grad_slots[1] * np_tile : nullptr,
                    sop.grad_slots[2] >= 0 ? out_base + sop.grad_slots[2] * np_tile : nullptr
                };
                double* strong = tiled.stab_strong.data();
                for (int el = 0; el < nb; ++el) {
                    const int e = e0 + el;
                    const int start_tile = el * nq;
                    const int start_glob = e * nq;
                    for (int q = 0; q < nq; ++q) {
                        double s = val_ptr[start_tile + q];
                        const double* Dq = D + (start_glob + q) * dim * nq;
                        for (int d = 0; d < dim; ++d) {
                            const double* Dqd = Dq + d * nq;
                            const double* fd = flux_ptrs[d] + start_tile;
                            double div = 0.0;
                            for (int j = 0; j < nq; ++j) div += Dqd[j] * fd[j];
                            s -= div;
                        }
                        strong[q] = s;
                    }
                    for (int d = 0; d < dim; ++d) {
                        const double* taud = tau + d * np + start_glob;
                        double* fd = flux_ptrs[d] + start_tile;
                        for (int q = 0; q < nq; ++q) fd[q] += taud[q] * strong[q];
                    }
                }
            }
            if (profile_on) {
                const auto t1 = Clock::now();
                mat_seconds += std::chrono::duration<double>(t1 - t0).count();
                t0 = t1;
            }

            // 2d. Tile integrate
            for (const auto& fout : batch.out_fields) {
                auto& fb = tiled.buffers[fout.buffer_idx];
                double* eout = fb.edof_out.HostReadWrite();
                if (fout.h1) {
                    TiledDetail::integrateTileH1(*fout.h1, e0, nb, np_tile,
                                                 tiled.out_tile.data(), fout.val_slot,
                                                 fout.grad_slots, fout.integrate_val,
                                                 fout.integrate_grad, eout);
                } else {
                    for (const auto& v : fout.views) {
                        TiledDetail::integrateTileNonH1(*v.vq, e0, nb, np_tile,
                                                        tiled.out_tile.data(),
                                                        v.slot_channels, eout);
                    }
                }
            }
            if (profile_on) {
                const auto t1 = Clock::now();
                integ_seconds += std::chrono::duration<double>(t1 - t0).count();
            }
        }
    }

    // 3. Scatter element DOFs -> true DOFs ONCE per output field.
    if (profile_on) t0 = Clock::now();
    for (auto& fb : tiled.buffers) {
        if (!fb.is_output) continue;
        if (fb.h1) {
            if (fb.prolongation) {
                fb.h1->restriction().MultTranspose(fb.edof_out, fb.local_out);
                fb.prolongation->MultTranspose(fb.local_out, fb.true_out);
            } else {
                fb.h1->restriction().MultTranspose(fb.edof_out, fb.true_out);
            }
        } else {
            const auto& vq = *fb.non_h1_vq;
            const int* off = vq.scatterOffsets().HostRead();
            const int* idx = vq.scatterIndices().HostRead();
            const double* e = fb.edof_out.HostRead();
            double* l = fb.local_out.HostWrite();
            const int lsize = fb.local_out.Size();
            for (int i = 0; i < lsize; ++i) {
                double sum = 0.0;
                for (int k = off[i]; k < off[i + 1]; ++k) {
                    const int j = idx[k];
                    sum += j >= 0 ? e[j] : -e[-1 - j];
                }
                l[i] = sum;
            }
            if (fb.prolongation) fb.prolongation->MultTranspose(fb.local_out, fb.true_out);
            else fb.true_out = fb.local_out;
        }
        auto out = block(value, layout_, fb.field);
        out += fb.true_out;
        out.SyncAliasMemory(value);
    }
    if (profile_on) {
        integ_seconds += std::chrono::duration<double>(Clock::now() - t0).count();
        PerformanceScope::recordChild("quadrature.interpolate", interp_seconds);
        PerformanceScope::recordChild("material.linearization_apply", mat_seconds);
        PerformanceScope::recordChild("quadrature.integrate", integ_seconds);
    }
}

} // namespace Nexus
