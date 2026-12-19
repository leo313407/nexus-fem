#!/usr/bin/python3
"""Independent 2D cell-centered FV/FD reference solver (SciPy) for AP1000 Option A.
STRICTLY for cross-discretization correctness validation (NEVER speed comparison)."""
import argparse
import csv
import json
import time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

WORK = Path(__file__).resolve().parent
LX, LY = 2.0, 3.0
EPS = 0.5535261763251468
AREA_DENSITY = 187.9889783894119
U_EFF = 3300.0
H_EXCH = U_EFF * AREA_DENSITY
W_RES = 1.7
GRAV = -9.81
E_F = 3.204353268e-11
NU_Y = 2.43
ETA_FISS = (1.0 - EPS) * E_F / NU_Y
RHO_S = 10960.0
BETA = 0.0065
LAM = 0.0785
VN = 2200.0
INV_VN = 1.0 / VN
H_ROBIN = 1.0 / 2.1312
P_OUT = 15.5e6
T_IN0 = 563.15
U_IN = 5.0


def rho_f(T):
    th = T - 273.15
    return 598.24 + 2.93 * th - 0.00836 * th * th


def cp_f(T):
    th = T - 273.15
    return 20600.0 - 126.0 * th + 0.2539 * th * th


def h_f(T):
    th, ref = T - 273.15, T_IN0 - 273.15
    return (T - T_IN0) * (20600.0 - 63.0 * (th + ref) + (0.2539 / 3.0) * (th * th + th * ref + ref * ref))


def k_f(T):
    th = T - 273.15
    return 0.335 + 0.0034 * th - 8.82e-6 * th * th


def k_s(T):
    th = T - 273.15
    return 7.81 - 0.0083 * th + 3.036e-6 * th * th


def h_s(T):
    th, ref = T - 273.15, T_IN0 - 273.15
    return (T - T_IN0) * (244.91 + 0.02375 * (th + ref) + (2.58e-5 / 3.0) * (th * th + th * ref + ref * ref))


def nuc_D(Ts, Tf):
    return 0.0138 + 2.80e-5 * (Tf - T_IN0)


def nuc_Sa(Ts, Tf):
    return 2.5693 + 5.00e-5 * (Ts - T_IN0) - 1.35e-3 * (Tf - T_IN0)


def nuc_nuSf(Ts, Tf):
    return 2.6500 - 1.50e-5 * (Ts - T_IN0) - 2.05e-3 * (Tf - T_IN0)


def unpack(U, nx, ny):
    n = nx * ny
    return (U[0:n].reshape(ny, nx), U[n:2*n].reshape(ny, nx),
            U[2*n:3*n].reshape(ny, nx), U[3*n:4*n].reshape(ny, nx),
            U[4*n:5*n].reshape(ny, nx))


def residual(U, nx, ny, dt=None, U_prev=None, dSa_ext=0.0, T_in=T_IN0, lateral=False):
    dx, dz = LX / nx, LY / ny
    phi, C, p, Ts, Tf = unpack(U, nx, ny)
    D = nuc_D(Ts, Tf)
    Sa = nuc_Sa(Ts, Tf) + dSa_ext
    nuSf = nuc_nuSf(Ts, Tf)

    # 1. Neutron diffusion (-div(D grad phi) + (Sa - (1-beta)nuSf)phi - lam*C + storage)
    Dx = 2.0 * D[:, :-1] * D[:, 1:] / (D[:, :-1] + D[:, 1:])
    Dz = 2.0 * D[:-1, :] * D[1:, :] / (D[:-1, :] + D[1:, :])
    fx = Dx * (phi[:, 1:] - phi[:, :-1]) / dx
    fz = Dz * (phi[1:, :] - phi[:-1, :]) / dz
    # Milne Robin BC: D grad_n phi + H_ROBIN * phi_w = 0 => outward flux = H_ROBIN*phi_c/(1 + H_ROBIN*dn/(2*D_c))
    div_phi = np.zeros_like(phi)
    div_phi[:, :-1] -= fx / dx
    div_phi[:, 1:] += fx / dx
    div_phi[:-1, :] -= fz / dz
    div_phi[1:, :] += fz / dz
    div_phi[:, 0] += (H_ROBIN * phi[:, 0] / (1.0 + H_ROBIN * dx / (2.0 * D[:, 0]))) / dx
    div_phi[:, -1] += (H_ROBIN * phi[:, -1] / (1.0 + H_ROBIN * dx / (2.0 * D[:, -1]))) / dx
    div_phi[0, :] += (H_ROBIN * phi[0, :] / (1.0 + H_ROBIN * dz / (2.0 * D[0, :]))) / dz
    div_phi[-1, :] += (H_ROBIN * phi[-1, :] / (1.0 + H_ROBIN * dz / (2.0 * D[-1, :]))) / dz
    R_phi = div_phi + (Sa - (1.0 - BETA) * nuSf) * phi - LAM * C

    # 2. Precursor
    R_C = LAM * C - BETA * nuSf * phi

    # 3. Quasi-steady pressure & face mass fluxes (strictly axial G = (0, Gz) by default;
    #    pass --lateral to include lateral buoyancy crossflow Gx for sensitivity testing)
    k_p = EPS * EPS / W_RES
    rf = rho_f(Tf)
    Gx = -k_p * (p[:, 1:] - p[:, :-1]) / dx if lateral else None
    rf_z = 0.5 * (rf[:-1, :] + rf[1:, :])
    Gz = k_p * (rf_z * GRAV - (p[1:, :] - p[:-1, :]) / dz)
    Gz_in = EPS * rho_f(T_in) * U_IN
    rf_top = rf[-1, :]
    Gz_top = k_p * (rf_top * GRAV - (P_OUT - p[-1, :]) / (0.5 * dz))
    R_p = np.zeros_like(p)
    if lateral:
        R_p[:, :-1] += Gx / dx
        R_p[:, 1:] -= Gx / dx
    R_p[:-1, :] += Gz / dz
    R_p[1:, :] -= Gz / dz
    R_p[0, :] -= Gz_in / dz
    R_p[-1, :] += Gz_top / dz

    # 4. Solid temperature (4 adiabatic walls)
    ks_a = k_s(Ts)
    ksx = 2.0 * ks_a[:, :-1] * ks_a[:, 1:] / (ks_a[:, :-1] + ks_a[:, 1:])
    ksz = 2.0 * ks_a[:-1, :] * ks_a[1:, :] / (ks_a[:-1, :] + ks_a[1:, :])
    qsx = -ksx * (Ts[:, 1:] - Ts[:, :-1]) / dx
    qsz = -ksz * (Ts[1:, :] - Ts[:-1, :]) / dz
    R_Ts = H_EXCH * (Ts - Tf) - ETA_FISS * nuSf * phi
    R_Ts[:, :-1] += qsx / dx
    R_Ts[:, 1:] -= qsx / dx
    R_Ts[:-1, :] += qsz / dz
    R_Ts[1:, :] -= qsz / dz

    # 5. Fluid enthalpy (conduction + upwind enthalpy advection + exchange)
    kf_a = EPS * k_f(Tf)
    kfx = 2.0 * kf_a[:, :-1] * kf_a[:, 1:] / (kf_a[:, :-1] + kf_a[:, 1:])
    kfz = 2.0 * kf_a[:-1, :] * kf_a[1:, :] / (kf_a[:-1, :] + kf_a[1:, :])
    qfx = -kfx * (Tf[:, 1:] - Tf[:, :-1]) / dx
    qfz = -kfz * (Tf[1:, :] - Tf[:-1, :]) / dz
    hf = h_f(Tf)
    # Upwind enthalpy flux
    Hz = np.where(Gz >= 0, Gz * hf[:-1, :], Gz * hf[1:, :])
    H_in = Gz_in * h_f(T_in)
    H_top = Gz_top * hf[-1, :]
    q_in_cond = -kf_a[0, :] * (Tf[0, :] - T_in) / (0.5 * dz)
    R_Tf = -H_EXCH * (Ts - Tf)
    if lateral:
        Hx = np.where(Gx >= 0, Gx * hf[:, :-1], Gx * hf[:, 1:])
        R_Tf[:, :-1] += (qfx + Hx) / dx
        R_Tf[:, 1:] -= (qfx + Hx) / dx
    else:
        R_Tf[:, :-1] += qfx / dx
        R_Tf[:, 1:] -= qfx / dx
    R_Tf[:-1, :] += (qfz + Hz) / dz
    R_Tf[1:, :] -= (qfz + Hz) / dz
    R_Tf[0, :] -= (q_in_cond + H_in) / dz
    R_Tf[-1, :] += H_top / dz

    if dt is not None and U_prev is not None:
        phi0, C0, _, Ts0, Tf0 = unpack(U_prev, nx, ny)
        R_phi += INV_VN * (phi - phi0) / dt
        R_C += (C - C0) / dt
        R_Ts += (1.0 - EPS) * RHO_S * (h_s(Ts) - h_s(Ts0)) / dt
        R_Tf += EPS * (rf * hf - rho_f(Tf0) * h_f(Tf0)) / dt

    return np.concatenate([R_phi.ravel(), R_C.ravel(), R_p.ravel(), R_Ts.ravel(), R_Tf.ravel()])


def build_colored_jacobian(U, nx, ny, dt=None, U_prev=None, dSa_ext=0.0, T_in=T_IN0, lateral=False):
    """Exact 5-point stencil colored finite-difference Jacobian across all 5 fields (45 colors)."""
    n_cell = nx * ny
    R0 = residual(U, nx, ny, dt, U_prev, dSa_ext, T_in, lateral=lateral)
    scales = np.array([1e18, 1e17, 1e6, 100.0, 100.0])
    rows_all, cols_all, vals_all = [], [], []
    ii, jj = np.meshgrid(np.arange(ny), np.arange(nx), indexing="ij")
    c_mod = ((ii % 3) * 3 + (jj % 3)).ravel()
    nbr_offsets = [(0, 0), (-1, 0), (1, 0), (0, -1), (0, 1)]
    for f_col in range(5):
        eps_col = 1e-8 * scales[f_col]
        for color in range(9):
            mask = c_mod == color
            idx_c = f_col * n_cell + np.where(mask)[0]
            U_p = U.copy()
            U_p[idx_c] += eps_col
            dR = (residual(U_p, nx, ny, dt, U_prev, dSa_ext, T_in, lateral=lateral) - R0) / eps_col
            iy, ix = np.where(mask.reshape(ny, nx))
            col_cells = iy * nx + ix
            cols = f_col * n_cell + col_cells
            for dy, dx in nbr_offsets:
                ny_i, nx_i = iy + dy, ix + dx
                ok = (ny_i >= 0) & (ny_i < ny) & (nx_i >= 0) & (nx_i < nx)
                if not np.any(ok):
                    continue
                rcells = ny_i[ok] * nx + nx_i[ok]
                ccols = cols[ok]
                for f_row in range(5):
                    v = dR[f_row * n_cell + rcells]
                    nz = np.abs(v) > 0.0
                    if np.any(nz):
                        rows_all.append(f_row * n_cell + rcells[nz])
                        cols_all.append(ccols[nz])
                        vals_all.append(v[nz])
    return R0, sp.csc_matrix((np.concatenate(vals_all), (np.concatenate(rows_all), np.concatenate(cols_all))), shape=(5 * n_cell, 5 * n_cell))


def solve_newton(U0, nx, ny, dt=None, U_prev=None, dSa_ext=0.0, T_in=T_IN0, max_it=12, lateral=False):
    U = U0.copy()
    n_cell = nx * ny
    rscales = np.repeat(np.array([1e18, 1e16, 1e3, 1e8, 1e8]), n_cell)
    uscales = np.repeat(np.array([1e18, 1e17, 1e7, 1e3, 1e3]), n_cell)
    for it in range(max_it):
        R, J = build_colored_jacobian(U, nx, ny, dt, U_prev, dSa_ext, T_in, lateral=lateral)
        rnorm = float(np.linalg.norm(R / rscales))
        if rnorm < 1e-9:
            return U, it, rnorm
        dU = spla.spsolve(J, -R)
        step_rel = float(np.linalg.norm(dU / uscales) / max(1.0, np.linalg.norm(U / uscales)))
        alpha = 1.0
        for _ in range(16):
            U_try = U + alpha * dU
            phi_t, C_t, _, Ts_t, Tf_t = unpack(U_try, nx, ny)
            if (np.min(phi_t) > 0.0 and np.min(C_t) > 0.0 and
                    np.min(Ts_t) > 523.15 and np.max(Ts_t) < 2773.15 and
                    np.min(Tf_t) > 523.15 and np.max(Tf_t) < 673.15):
                R_try = residual(U_try, nx, ny, dt, U_prev, dSa_ext, T_in, lateral=lateral)
                if np.linalg.norm(R_try / rscales) < rnorm or rnorm < 1e-6:
                    U = U_try
                    break
            alpha *= 0.5
        else:
            raise RuntimeError(f"SciPy FV Newton line search stalled at it={it}, rnorm={rnorm:.3e}")
        if step_rel < 1e-10 and rnorm < 1e-4:
            R_fin = residual(U, nx, ny, dt, U_prev, dSa_ext, T_in, lateral=lateral)
            return U, it + 1, float(np.linalg.norm(R_fin / rscales))
    R_fin = residual(U, nx, ny, dt, U_prev, dSa_ext, T_in, lateral=lateral)
    return U, max_it, float(np.linalg.norm(R_fin / rscales))


def prolongate_2x(U_c, nx_c, ny_c):
    """Smooth bilinear 2x prolongation between cell centers."""
    nx_f, ny_f = 2 * nx_c, 2 * ny_c
    yc = np.clip((np.arange(ny_f) + 0.5) * 0.5 - 0.5, 0.0, ny_c - 1.0)
    xc = np.clip((np.arange(nx_f) + 0.5) * 0.5 - 0.5, 0.0, nx_c - 1.0)
    y0 = np.floor(yc).astype(int)
    x0 = np.floor(xc).astype(int)
    y1 = np.minimum(y0 + 1, ny_c - 1)
    x1 = np.minimum(x0 + 1, nx_c - 1)
    wy = (yc - y0)[:, None]
    wx = (xc - x0)[None, :]
    parts = []
    for arr in unpack(U_c, nx_c, ny_c):
        interp = ((1 - wy) * ((1 - wx) * arr[np.ix_(y0, x0)] + wx * arr[np.ix_(y0, x1)]) +
                  wy * ((1 - wx) * arr[np.ix_(y1, x0)] + wx * arr[np.ix_(y1, x1)]))
        parts.append(interp.ravel())
    return np.concatenate(parts)


def solve_steady(nx, ny, U_init=None, lateral=False):
    if U_init is None:
        n_cell = nx * ny
        U = np.concatenate([
            np.full(n_cell, 8.0e18),
            np.full(n_cell, 1.7292993630573248e18),
            np.full(n_cell, P_OUT),
            np.full(n_cell, 755.0),
            np.full(n_cell, 578.0),
        ])
        for dt_ptc in (0.02, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0):
            U, _, _ = solve_newton(U, nx, ny, dt=dt_ptc, U_prev=U, max_it=10, lateral=lateral)
        return solve_newton(U, nx, ny, max_it=12, lateral=lateral)
    return solve_newton(U_init, nx, ny, max_it=12, lateral=lateral)


def summarize_state(U, nx, ny):
    phi, C, p, Ts, Tf = unpack(U, nx, ny)
    nuSf = nuc_nuSf(Ts, Tf)
    q_dens = ETA_FISS * nuSf * phi
    cell_area = (LX / nx) * (LY / ny)
    power_W_m = float(np.sum(q_dens) * cell_area)
    return {
        "nx": nx,
        "ny": ny,
        "power_MW_per_m": power_W_m / 1e6,
        "q_avg_MW_m3": power_W_m / (LX * LY) / 1e6,
        "phi_mean": float(np.mean(phi)),
        "phi_max": float(np.max(phi)),
        "Ts_mean_C": float(np.mean(Ts) - 273.15),
        "Ts_max_C": float(np.max(Ts) - 273.15),
        "Tf_mean_C": float(np.mean(Tf) - 273.15),
        "Tf_out_C": float(np.mean(Tf[-1, :]) - 273.15),
        "Tf_max_C": float(np.max(Tf) - 273.15),
        "dp_kPa": float((np.mean(p[0, :]) - np.mean(p[-1, :])) / 1e3),
    }


def solve_steady_chord(nx, ny, U_init, lateral=False, max_it=15):
    """Chord-Newton steady solver using reused sparse LU (recommended for 400x400)."""
    n_cell = nx * ny
    U = U_init.copy()
    rscales = np.repeat(np.array([1e18, 1e16, 1e3, 1e8, 1e8]), n_cell)
    uscales = np.repeat(np.array([1e18, 1e17, 1e7, 1e3, 1e3]), n_cell)
    lu = None
    step_rel = 1.0
    r0 = None
    for it in range(max_it):
        R = residual(U, nx, ny, lateral=lateral)
        rnorm = float(np.linalg.norm(R / rscales))
        if r0 is None:
            r0 = rnorm
        if rnorm < 1e-9 or (step_rel < 1e-10 and rnorm < 1e-4):
            return U, it, rnorm, rnorm / max(r0, 1e-30), True
        if lu is None or it == 1:
            _, J = build_colored_jacobian(U, nx, ny, lateral=lateral)
            lu = spla.splu(J)
        dU = lu.solve(-R)
        step_rel = float(np.linalg.norm(dU / uscales) / max(1.0, np.linalg.norm(U / uscales)))
        U = U + dU
    R_fin = residual(U, nx, ny, lateral=lateral)
    rnorm_fin = float(np.linalg.norm(R_fin / rscales))
    converged = bool(rnorm_fin < 1e-9 or (step_rel < 1e-10 and rnorm_fin < 1e-4))
    return U, max_it, rnorm_fin, rnorm_fin / max(r0, 1e-30), converged


def main():
    parser = argparse.ArgumentParser(description="Independent SciPy FV reference solver for the 2D simplified PWR benchmark.")
    parser.add_argument("--lateral", action="store_true", help="Enable lateral buoyancy crossflow Gx for 2D flow sensitivity (default: strictly axial Gx=0 matching NEXUS).")
    parser.add_argument("--n400", action="store_true", help="Also solve 400x400 steady state via chord-Newton splu (~8.5 min, ~8 GiB RAM).")
    args = parser.parse_args()

    t_start = time.perf_counter()
    data_dir = WORK / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    summary = {"flow_model": "2d_lateral_Gx" if args.lateral else "axial_only_Gx_eq_0", "steady": {}, "transients": {}}
    traj_rows = []
    U100_steady = None

    U_prev_ss = None
    meshes = (50, 100, 200, 400) if args.n400 else (50, 100, 200)
    for n in meshes:
        U0 = prolongate_2x(U_prev_ss, n // 2, n // 2) if U_prev_ss is not None else None
        if n == 400:
            U_ss, its, rn, r_rel, conv = solve_steady_chord(n, n, U0, lateral=args.lateral)
            if not conv:
                raise RuntimeError(f"SciPy FV 400x400 did not converge after {its} iterations (scaled_res={rn:.3e})")
        else:
            r0_n = float(np.linalg.norm(residual(U0, n, n, lateral=args.lateral) / np.repeat(np.array([1e18, 1e16, 1e3, 1e8, 1e8]), n * n))) if U0 is not None else 1.0
            U_ss, its, rn = solve_steady(n, n, U_init=U0, lateral=args.lateral)
            r_rel = rn / max(r0_n, 1e-30)
        U_prev_ss = U_ss
        st = summarize_state(U_ss, n, n)
        st.update(newton_iters=its, scaled_res=rn, rel_res_to_init=r_rel)
        summary["steady"][f"n{n}"] = st
        if n == 100:
            U100_steady = U_ss.copy()
            phi_s, _, p_s, Ts_s, Tf_s = unpack(U_ss, n, n)
            np.savez_compressed(data_dir / "scipy_fv100_steady.npz", phi=phi_s, p=p_s, Ts=Ts_s, Tf=Tf_s)
        print(f"SciPy FV steady n={n}: q_avg={st['q_avg_MW_m3']:.3f} MW/m3, Ts_max={st['Ts_max_C']:.2f} C, Tf_out={st['Tf_out_C']:.2f} C, its={its}, res={rn:.2e}", flush=True)

    # Transients A & B on n=100, dt=0.02s
    dt = 0.02
    nsteps = int(round(2.0 / dt))
    for label, mode in (("transA", "A"), ("transB", "B")):
        U = U100_steady.copy()
        st0 = summarize_state(U, 100, 100)
        traj_rows.append({"mode": label, "time": 0.0, **st0})
        for k in range(1, nsteps + 1):
            t = k * dt
            dSa = (-0.00913 * min(t / 0.2, 1.0)) if mode == "A" else 0.0
            Tin = (563.15 - 10.0 * min(t / 0.5, 1.0)) if mode == "B" else T_IN0
            U, _, _ = solve_newton(U, 100, 100, dt=dt, U_prev=U, dSa_ext=dSa, T_in=Tin, max_it=10, lateral=args.lateral)
            st = summarize_state(U, 100, 100)
            traj_rows.append({"mode": label, "time": round(t, 6), **st})
        summary["transients"][label] = traj_rows[-1]
        print(f"SciPy FV {label} t=2.0s: P={traj_rows[-1]['power_MW_per_m']:.3f} MW/m, Ts_mean={traj_rows[-1]['Ts_mean_C']:.3f} C, Tf_out={traj_rows[-1]['Tf_out_C']:.3f} C", flush=True)

    with (data_dir / "scipy_transients.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(traj_rows[0].keys()))
        w.writeheader()
        w.writerows(traj_rows)
    (data_dir / "scipy_cross_validation.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Done SciPy reference in {time.perf_counter() - t_start:.1f}s")


if __name__ == "__main__":
    main()
