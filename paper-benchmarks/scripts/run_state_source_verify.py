#!/usr/bin/env python3
"""Direct verification of all 5 state-source combinations for bilinear k(T, p)
using the exact frozen 261215 NEXUS binary (CPU and CUDA) checked against an
independent NumPy Q1 finite-element assembly of R(U_0) and exact tangent matrices J_combo.

Tests all 5 combinations of (T_src, p_src) in:
  1. (Current,  Current)  -> delta k = k_T dT + k_p dp
  2. (Current,  Snapshot) -> delta k = k_T dT
  3. (Current,  Accepted) -> delta k = k_T dT
  4. (Snapshot, Current)  -> delta k = k_p dp
  5. (Accepted, Accepted) -> delta k = 0
Plus frozen-value sensitivity tests proving frozen inputs are actually read by the residual."""
from __future__ import annotations

import argparse
import json
import os
import pathlib
import shutil
import subprocess
import numpy as np
import yaml

OUT_DIR = pathlib.Path("output/state_source_verify")
BIN = pathlib.Path(shutil.which("nexus") or "build/framework/nexus")

NX, NY = 8, 8
K0, AT, T0, AP, P0 = 2.0, 0.005, 300.0, 2.0e-5, 1.0e5
SRC_T = 50.0
T_INIT, T_LEFT, T_RIGHT = 340.0, 330.0, 350.0
P_INIT, P_LEFT, P_RIGHT = 1.5e5, 1.4e5, 1.6e5


def k_law(T, p):
    fT = 1.0 + AT * (T - T0)
    fp = 1.0 + AP * (p - P0)
    k = K0 * fT * fp
    kT = K0 * AT * fp
    kp = K0 * fT * AP
    return k, kT, kp


def write_bilinear_table(path: pathlib.Path) -> None:
    p_vals = [1.0e5, 3.0e5]
    t_vals = [200.0, 600.0]
    # yaml_grid convention: values[i_temperature][i_pressure]
    vals = [[float(k_law(t, p)[0]) for p in p_vals] for t in t_vals]
    path.write_text(yaml.safe_dump({"pressure": p_vals, "temperature": t_vals, "values": vals}, sort_keys=False))


def make_case(table_path: pathlib.Path, t_level: str, p_level: str, device: str,
              t_frozen_val: float | None = None, p_frozen_val: float | None = None) -> dict:
    fields = [
        {"name": "T", "mesh": "box", "family": "H1", "order": 1, "quantity": "temperature", "unit": "K", "initial_value": T_INIT},
        {"name": "p", "mesh": "box", "family": "H1", "order": 1, "quantity": "pressure", "unit": "Pa", "initial_value": P_INIT},
    ]
    if t_frozen_val is not None:
        fields.append({"name": "T_ext", "mesh": "box", "family": "H1", "order": 1, "quantity": "temperature", "unit": "K", "initial_value": t_frozen_val})
    if p_frozen_val is not None:
        fields.append({"name": "p_ext", "mesh": "box", "family": "H1", "order": 1, "quantity": "pressure", "unit": "Pa", "initial_value": p_frozen_val})

    t_field = "T_ext" if t_frozen_val is not None else "T"
    p_field = "p_ext" if p_frozen_val is not None else "p"

    return {
        "case_version": 3,
        "runtime": {"device": device, "device_policy": "round_robin_shared"},
        "modules": ["thermal"],
        "meshes": [{"name": "box", "nx": NX, "ny": NY, "lx": 1.0, "ly": 1.0, "parallel": True}],
        "fields": fields,
        "materials": [{
            "id": "mat", "name": "mat", "model": "analytic", "phase": "solid",
            "properties": {
                "thermal_conductivity": {
                    "provider": "material_library.table_2d",
                    "unit": "W/(m K)",
                    "execution": "device_native",
                    "parameters": {
                        "file": str(table_path),
                        "table_type": "yaml_grid",
                        "pressure_key": "pressure",
                        "temperature_key": "temperature",
                        "values_key": "values",
                        "out_of_range": "clamp",
                    },
                }
            },
        }],
        "material_maps": [{"name": "m_map", "mesh": "box", "assignments": [{"material": "mat", "attributes": [1]}]}],
        "systems": [
            {
                "name": "heat",
                "type": "composed",
                "assembly": "partial",
                "equation": {
                    "fields": ["T"],
                    "kernels": [
                        {
                            "name": "diff", "type": "thermal.conduction", "test_field": "T",
                            "bindings": {"temperature": {"field": "T", "unit": "K", "time_level": "current"}},
                            "material_map": "m_map",
                            "material_state": {
                                "temperature": {"field": t_field, "unit": "K", "time_level": t_level},
                                "pressure": {"field": p_field, "unit": "Pa", "time_level": p_level},
                            },
                            "integration_order": 4,
                        },
                        {
                            "name": "src", "type": "source", "test_field": "T",
                            "parameters": {"expression": f"{SRC_T} + 0*x"},
                        },
                    ],
                    "boundary_conditions": [
                        {"name": "bc_T_left", "type": "dirichlet", "field": "T", "attributes": [4], "value": T_LEFT, "unit": "K"},
                        {"name": "bc_T_right", "type": "dirichlet", "field": "T", "attributes": [2], "value": T_RIGHT, "unit": "K"},
                    ],
                },
            },
            {
                "name": "press_eq",
                "type": "composed",
                "assembly": "partial",
                "equation": {
                    "fields": ["p"],
                    "kernels": [
                        {"name": "p_diff", "type": "diffusion", "test_field": "p", "trial_field": "p"},
                        {"name": "p_src", "type": "source", "test_field": "p", "parameters": {"expression": "200000.0 + 0*x"}},
                    ],
                    "boundary_conditions": [
                        {"name": "bc_p_left", "type": "dirichlet", "field": "p", "attributes": [4], "value": P_LEFT, "unit": "Pa"},
                        {"name": "bc_p_right", "type": "dirichlet", "field": "p", "attributes": [2], "value": P_RIGHT, "unit": "Pa"},
                    ],
                },
            },
        ],
        "solve": {
            "mode": "steady",
            "groups": [{
                "name": "coupled",
                "equations": ["heat", "press_eq"],
                "solve_mode": "nonlinear",
                "solver": {"type": "gmres", "preconditioner": "none", "relative_tolerance": 1e-13, "absolute_tolerance": 1e-15, "max_iterations": 500, "krylov_dimension": 200},
                "newton": {"tangent": "analytic", "relative_tolerance": 1e-14, "max_iterations": 1, "max_backtracks": 0},
            }],
        },
        "output": {"directory": "solution", "metrics": "metrics.json"},
    }


def load_gf(path: pathlib.Path) -> np.ndarray:
    txt = path.read_text()
    vals = [float(x) for x in txt.split("Ordering: 0", 1)[1].split()]
    return np.array(vals, dtype=float)


def run_step(case_dict: dict, run_dir: pathlib.Path, expected_rc: int = 0) -> tuple[np.ndarray, np.ndarray, dict]:
    sol_dir = run_dir / "solution"
    if sol_dir.exists():
        shutil.rmtree(sol_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    case_path = run_dir / "case.yaml"
    case_path.write_text(yaml.safe_dump(case_dict, sort_keys=False))
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    ld = "/usr/local/mpich/lib:/usr/local/cuda-13.4/lib64"
    env["LD_LIBRARY_PATH"] = ld + (":" + env["LD_LIBRARY_PATH"] if env.get("LD_LIBRARY_PATH") else "")
    cmd = [str(BIN), str(case_path), "--output", str(sol_dir), "--no-vis", "--metrics", "metrics.json"]
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
    if proc.returncode != expected_rc:
        raise RuntimeError(f"Unexpected rc={proc.returncode} (expected {expected_rc}) in {run_dir}\n{proc.stdout}\n{proc.stderr}")
    t_gf = sol_dir / "T.rank000000.gf"
    p_gf = sol_dir / "p.rank000000.gf"
    m_path = sol_dir / "metrics.json"
    if not t_gf.exists() or not p_gf.exists() or not m_path.exists():
        raise RuntimeError(f"Missing output in {run_dir}: rc={proc.returncode}\n{proc.stdout}\n{proc.stderr}")
    meta = json.loads(m_path.read_text())
    assert meta.get("exit_code") == expected_rc, f"metrics exit_code={meta.get('exit_code')} != {expected_rc} in {run_dir}"
    return load_gf(t_gf), load_gf(p_gf), meta


def load_mesh_q1(mesh_path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, list[int]]:
    """Parse MFEM v1.0 mesh saved by NEXUS to get exact vertex coordinates, quad connectivity, and Dirichlet nodes."""
    lines = [ln.strip() for ln in mesh_path.read_text().splitlines() if ln.strip()]
    i = lines.index("elements") + 1
    ne = int(lines[i]); i += 1
    elems = []
    for _ in range(ne):
        parts = lines[i].split(); i += 1
        elems.append([int(x) for x in parts[2:6]])
    i = lines.index("vertices") + 1
    nv = int(lines[i]); i += 1
    if lines[i] == "nodes":
        raw = mesh_path.read_text().split("Ordering: 1", 1)[1].split()
        vals = [float(x) for x in raw[:2 * nv]]
        coords = np.array(vals, dtype=float).reshape(nv, 2)
    else:
        dim = int(lines[i]); i += 1
        coords = np.zeros((nv, dim))
        for k in range(nv):
            coords[k] = [float(x) for x in lines[i].split()[:dim]]; i += 1
    ess = [k for k in range(nv) if coords[k, 0] < 1e-12 or coords[k, 0] > 1.0 - 1e-12]
    return coords, np.array(elems, dtype=int), ess


def assemble_independent_q1(coords: np.ndarray, elems: np.ndarray, ess: list[int],
                            T_base: np.ndarray, p_base: np.ndarray,
                            T_mat: np.ndarray, p_mat: np.ndarray,
                            diff_T: bool, diff_p: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Assemble exact Q1 heat residual R_T and exact Jacobian blocks (J_TT, J_Tp) on exact NEXUS mesh ordering."""
    nv = coords.shape[0]
    gq, gw = np.polynomial.legendre.leggauss(3)
    R_T = np.zeros(nv)
    J_TT = np.zeros((nv, nv))
    J_Tp = np.zeros((nv, nv))
    for nodes in elems:
        xy = coords[nodes]  # (4, 2)
        tb = T_base[nodes]
        tm = T_mat[nodes]
        pm = p_mat[nodes]
        for xi, wx in zip(gq, gw):
            for eta, wy in zip(gq, gw):
                N = 0.25 * np.array([(1 - xi) * (1 - eta), (1 + xi) * (1 - eta), (1 + xi) * (1 + eta), (1 - xi) * (1 + eta)])
                dNdxi = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
                dNdeta = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
                Jmat = np.array([[dNdxi @ xy[:, 0], dNdxi @ xy[:, 1]], [dNdeta @ xy[:, 0], dNdeta @ xy[:, 1]]])
                detJ = abs(np.linalg.det(Jmat))
                invJT = np.linalg.inv(Jmat).T
                gradN = invJT @ np.vstack([dNdxi, dNdeta])  # (2, 4)
                dNdx, dNdy = gradN[0], gradN[1]
                wt = wx * wy * detJ
                gTx, gTy = float(dNdx @ tb), float(dNdy @ tb)
                k, kT, kp = k_law(float(N @ tm), float(N @ pm))
                for a in range(4):
                    ia = nodes[a]
                    R_T[ia] += wt * (k * (dNdx[a] * gTx + dNdy[a] * gTy) - SRC_T * N[a])
                    for b in range(4):
                        ib = nodes[b]
                        val_tt = k * (dNdx[a] * dNdx[b] + dNdy[a] * dNdy[b])
                        if diff_T:
                            val_tt += kT * N[b] * (dNdx[a] * gTx + dNdy[a] * gTy)
                        J_TT[ia, ib] += wt * val_tt
                        if diff_p:
                            J_Tp[ia, ib] += wt * kp * N[b] * (dNdx[a] * gTx + dNdy[a] * gTy)
    R_T[ess] = 0.0
    J_TT[ess, :] = 0.0
    J_Tp[ess, :] = 0.0
    for i in ess:
        J_TT[i, i] = 1.0
    return R_T, J_TT, J_Tp


def main() -> None:
    global OUT_DIR, BIN
    ap = argparse.ArgumentParser(description="State-source differentiation and Snapshot/Accepted separation verification.")
    ap.add_argument("--nexus-bin", type=pathlib.Path, default=BIN)
    ap.add_argument("--out-dir", type=pathlib.Path, default=OUT_DIR)
    ap.add_argument("--devices", nargs="+", default=["cpu", "cuda"])
    args = ap.parse_args()
    BIN, OUT_DIR = args.nexus_bin, args.out_dir
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    table = OUT_DIR / "k_bilinear.yaml"
    write_bilinear_table(table)

    combos = [
        ("current", "current", True, True),
        ("current", "snapshot", True, False),
        ("current", "accepted", True, False),
        ("snapshot", "current", False, True),
        ("accepted", "accepted", False, False),
    ]

    results = {}
    for dev in args.devices:
        dev_out = {}
        coords = elems = ess = T0_vec = p0_vec = None
        for tl, pl, dT, dP in combos:
            key = f"{tl}_{pl}"
            c = make_case(table, tl, pl, dev)
            c["solve"]["groups"][0]["newton"]["relative_tolerance"] = 0.9999
            c["solve"]["groups"][0]["newton"]["max_iterations"] = 1
            rdir = OUT_DIR / f"{dev}_{key}"
            T1, p1, _ = run_step(c, rdir, expected_rc=0)
            if coords is None:
                coords, elems, ess = load_mesh_q1(rdir / "solution/T.rank000000.mesh")
                nv = coords.shape[0]
                T0_vec = np.full(nv, T_INIT)
                p0_vec = np.full(nv, P_INIT)
                for k in range(nv):
                    if coords[k, 0] < 1e-12:
                        T0_vec[k] = T_LEFT; p0_vec[k] = P_LEFT
                    elif coords[k, 0] > 1.0 - 1e-12:
                        T0_vec[k] = T_RIGHT; p0_vec[k] = P_RIGHT
            dT_vec = T1 - T0_vec
            dp_vec = p1 - p0_vec
            nv = coords.shape[0]
            T_mat_vec = T0_vec if tl == "current" else np.full(nv, T_INIT)
            p_mat_vec = p0_vec if pl == "current" else np.full(nv, P_INIT)
            R_T, J_TT, J_Tp = assemble_independent_q1(coords, elems, ess, T0_vec, p0_vec, T_mat_vec, p_mat_vec, dT, dP)
            lin_res = J_TT @ dT_vec + J_Tp @ dp_vec + R_T
            rel_err_expected = float(np.linalg.norm(lin_res) / np.linalg.norm(R_T))
            _, J_TT_cc, J_Tp_cc = assemble_independent_q1(coords, elems, ess, T0_vec, p0_vec, T_mat_vec, p_mat_vec, True, True)
            _, J_TT_aa, J_Tp_aa = assemble_independent_q1(coords, elems, ess, T0_vec, p0_vec, T_mat_vec, p_mat_vec, False, False)
            err_vs_cc = float(np.linalg.norm(J_TT_cc @ dT_vec + J_Tp_cc @ dp_vec + R_T) / np.linalg.norm(R_T))
            err_vs_aa = float(np.linalg.norm(J_TT_aa @ dT_vec + J_Tp_aa @ dp_vec + R_T) / np.linalg.norm(R_T))
            dev_out[key] = {
                "expected_delta_k": ("kT*dT + kp*dp" if (dT and dP) else "kT*dT" if dT else "kp*dp" if dP else "0"),
                "rel_jvp_residual_vs_expected_matrix": rel_err_expected,
                "rel_jvp_residual_vs_full_CC_matrix": err_vs_cc,
                "rel_jvp_residual_vs_frozen_AA_matrix": err_vs_aa,
                "step_norm_dT": float(np.linalg.norm(dT_vec)),
            }

        nv = coords.shape[0]
        R_base_p, _, _ = assemble_independent_q1(coords, elems, ess, T0_vec, p0_vec, T0_vec, np.full(nv, P_INIT), True, False)
        R_base_t, _, _ = assemble_independent_q1(coords, elems, ess, T0_vec, p0_vec, np.full(nv, T_INIT), np.full(nv, P_INIT), False, False)

        c_ps = make_case(table, "current", "accepted", dev, p_frozen_val=2.5e5)
        c_ps["solve"]["groups"][0]["newton"]["relative_tolerance"] = 0.9999
        c_ps["solve"]["groups"][0]["newton"]["max_iterations"] = 1
        T1_ps, p1_ps, _ = run_step(c_ps, OUT_DIR / f"{dev}_frozen_p_shift", expected_rc=0)
        R_ps, JTT_ps, JTp_ps = assemble_independent_q1(coords, elems, ess, T0_vec, p0_vec, T0_vec, np.full(nv, 2.5e5), True, False)
        err_ps = float(np.linalg.norm(JTT_ps @ (T1_ps - T0_vec) + JTp_ps @ (p1_ps - p0_vec) + R_ps) / np.linalg.norm(R_ps))
        res_change_p = float(np.linalg.norm(R_ps - R_base_p) / np.linalg.norm(R_base_p))

        c_ts = make_case(table, "accepted", "accepted", dev, t_frozen_val=450.0, p_frozen_val=1.5e5)
        c_ts["solve"]["groups"][0]["newton"]["relative_tolerance"] = 0.9999
        c_ts["solve"]["groups"][0]["newton"]["max_iterations"] = 1
        T1_ts, p1_ts, _ = run_step(c_ts, OUT_DIR / f"{dev}_frozen_T_shift", expected_rc=0)
        R_ts, JTT_ts, JTp_ts = assemble_independent_q1(coords, elems, ess, T0_vec, p0_vec, np.full(nv, 450.0), np.full(nv, 1.5e5), False, False)
        err_ts = float(np.linalg.norm(JTT_ts @ (T1_ts - T0_vec) + JTp_ts @ (p1_ts - p0_vec) + R_ts) / np.linalg.norm(R_ts))
        res_change_t = float(np.linalg.norm(R_ts - R_base_t) / np.linalg.norm(R_base_t))

        dev_out["frozen_value_read_checks"] = {
            "frozen_p_2.5e5_expected_tangent_rel_err": err_ps,
            "frozen_p_2.5e5_residual_diff_rel_norm": res_change_p,
            "frozen_T_450K_expected_tangent_rel_err": err_ts,
            "frozen_T_450K_residual_diff_rel_norm": res_change_t,
        }

        # Direct Snapshot vs Accepted separation & sweep-update verification
        # Case 1 (Snapshot, 2-way Picard cycle g_p <-> g_T, relaxation=0.5):
        #   - Sweep 1 (tol=0.5): g_p updates p -> p^(1) != p_Accepted (1.5e5); g_T reads p_Snapshot = p^(1).
        #   - Sweep 2 (tol=0.15): g_p updates p -> p^(2) != p^(1) != p_Accepted; g_T tracks updated p_Snapshot = p^(2).
        #   - Rollback (tol=1e-15, max_it=1): unconverged Picard rolls back both fields to initial state.
        # Case 2 (Accepted, same equations with p bound at time_level="accepted"):
        #   - g_p updates p -> p*, while g_T MUST still read p_Accepted = 1.5e5 (not p*), with zero d/dp tangent.
        def make_part_case(p_level: str, n_sweeps: int, picard_tol: float,
                           with_cycle: bool = True, newton_max_it: int = 12, newton_rtol: float = 1e-13,
                           relax: float = 1.0, cpl_coeff: float = -5000.0) -> dict:
            p_kernels = [
                {"name": "p_diff", "type": "diffusion", "test_field": "p", "trial_field": "p"},
                {"name": "p_src", "type": "source", "test_field": "p", "parameters": {"expression": "600000.0 + 0*x"}},
            ]
            if with_cycle:
                p_kernels.insert(1, {"name": "p_t_cpl", "type": "mass", "test_field": "p", "trial_field": "T", "trial_state": "snapshot", "coefficient": cpl_coeff})
            return {
                "case_version": 3,
                "runtime": {"device": dev, "device_policy": "round_robin_shared"},
                "modules": ["thermal"],
                "meshes": [{"name": "box", "nx": NX, "ny": NY, "lx": 1.0, "ly": 1.0, "parallel": True}],
                "fields": [
                    {"name": "T", "mesh": "box", "family": "H1", "order": 1, "quantity": "temperature", "unit": "K", "initial_value": T_INIT},
                    {"name": "p", "mesh": "box", "family": "H1", "order": 1, "quantity": "pressure", "unit": "Pa", "initial_value": P_INIT},
                ],
                "materials": [{
                    "id": "mat", "name": "mat", "model": "analytic", "phase": "solid",
                    "properties": {
                        "thermal_conductivity": {
                            "provider": "material_library.table_2d",
                            "unit": "W/(m K)",
                            "execution": "device_native",
                            "parameters": {
                                "file": str(table),
                                "table_type": "yaml_grid",
                                "pressure_key": "pressure",
                                "temperature_key": "temperature",
                                "values_key": "values",
                                "out_of_range": "clamp",
                            },
                        }
                    },
                }],
                "material_maps": [{"name": "m_map", "mesh": "box", "assignments": [{"material": "mat", "attributes": [1]}]}],
                "systems": [
                    {
                        "name": "press_eq",
                        "type": "composed",
                        "assembly": "partial",
                        "equation": {
                            "fields": ["p"],
                            "kernels": p_kernels,
                            "boundary_conditions": [
                                {"name": "bc_p_left", "type": "dirichlet", "field": "p", "attributes": [4], "value": P_LEFT, "unit": "Pa"},
                                {"name": "bc_p_right", "type": "dirichlet", "field": "p", "attributes": [2], "value": P_RIGHT, "unit": "Pa"},
                            ],
                        },
                    },
                    {
                        "name": "heat",
                        "type": "composed",
                        "assembly": "partial",
                        "equation": {
                            "fields": ["T"],
                            "kernels": [
                                {
                                    "name": "diff", "type": "thermal.conduction", "test_field": "T",
                                    "bindings": {"temperature": {"field": "T", "unit": "K", "time_level": "current"}},
                                    "material_map": "m_map",
                                    "material_state": {
                                        "temperature": {"field": "T", "unit": "K", "time_level": "current"},
                                        "pressure": {"field": "p", "unit": "Pa", "time_level": p_level},
                                    },
                                    "integration_order": 4,
                                },
                                {
                                    "name": "src", "type": "source", "test_field": "T",
                                    "parameters": {"expression": f"{SRC_T} + 0*x"},
                                },
                            ],
                            "boundary_conditions": [
                                {"name": "bc_T_left", "type": "dirichlet", "field": "T", "attributes": [4], "value": T_LEFT, "unit": "K"},
                                {"name": "bc_T_right", "type": "dirichlet", "field": "T", "attributes": [2], "value": T_RIGHT, "unit": "K"},
                            ],
                        },
                    },
                ],
                "coupling": {
                    "scheme": "picard" if with_cycle else "staggered_once",
                    "relaxation_method": "fixed",
                    "relaxation": relax,
                    "relative_tolerance": picard_tol,
                    "max_iterations": n_sweeps,
                },
                "solve": {
                    "mode": "steady",
                    "groups": [
                        {
                            "name": "g_p",
                            "equations": ["press_eq"],
                            "solve_mode": "linear",
                            "solver": {"type": "gmres", "preconditioner": "none", "relative_tolerance": 1e-13, "absolute_tolerance": 1e-15, "max_iterations": 500, "krylov_dimension": 200},
                        },
                        {
                            "name": "g_T",
                            "equations": ["heat"],
                            "solve_mode": "nonlinear",
                            "solver": {"type": "gmres", "preconditioner": "none", "relative_tolerance": 1e-13, "absolute_tolerance": 1e-15, "max_iterations": 500, "krylov_dimension": 200},
                            "newton": (
                                {"tangent": "analytic", "relative_tolerance": newton_rtol, "absolute_tolerance": 1e-11, "max_iterations": newton_max_it, "max_backtracks": 8}
                                if newton_max_it > 1 else
                                {"tangent": "analytic", "relative_tolerance": newton_rtol, "max_iterations": newton_max_it, "max_backtracks": 0}
                            ),
                        },
                    ],
                },
                "output": {"directory": "solution", "metrics": "metrics.json"},
            }

        p_acc = np.full(nv, P_INIT)
        T_init_raw = np.full(nv, T_INIT)
        # Part A: Direct 1-step tangent & residual separation (g_p updates p -> p*, g_T takes 1 Newton step)
        T_st_snap, p_st_snap, _ = run_step(
            make_part_case("snapshot", 1, 0.5, with_cycle=False, newton_max_it=1, newton_rtol=0.9999),
            OUT_DIR / f"{dev}_sep_staggered_snapshot",
            expected_rc=0,
        )
        T_st_acc, p_st_acc, _ = run_step(
            make_part_case("accepted", 1, 0.5, with_cycle=False, newton_max_it=1, newton_rtol=0.9999),
            OUT_DIR / f"{dev}_sep_staggered_accepted",
            expected_rc=0,
        )
        R_sn, J_sn, _ = assemble_independent_q1(coords, elems, ess, T0_vec, p_st_snap, T0_vec, p_st_snap, True, False)
        R_sn_w, J_sn_w, _ = assemble_independent_q1(coords, elems, ess, T0_vec, p_acc, T0_vec, p_acc, True, False)
        err_st_snap = float(np.linalg.norm(J_sn @ (T_st_snap - T0_vec) + R_sn) / np.linalg.norm(R_sn))
        err_st_snap_wrong = float(np.linalg.norm(J_sn_w @ (T_st_snap - T0_vec) + R_sn_w) / np.linalg.norm(R_sn_w))

        R_ac, J_ac, _ = assemble_independent_q1(coords, elems, ess, T0_vec, p_acc, T0_vec, p_acc, True, False)
        R_ac_w, J_ac_w, _ = assemble_independent_q1(coords, elems, ess, T0_vec, p_st_acc, T0_vec, p_st_acc, True, False)
        err_st_acc = float(np.linalg.norm(J_ac @ (T_st_acc - T0_vec) + R_ac) / np.linalg.norm(R_ac))
        err_st_acc_wrong = float(np.linalg.norm(J_ac_w @ (T_st_acc - T0_vec) + R_ac_w) / np.linalg.norm(R_ac_w))

        # Part B: Multi-sweep Picard convergence on the same two-way coupled model (cpl_coeff=-500.0)
        # First capture the exact sweep-1 snapshot state of the same two-way model (diagnostic outer tol=1e10).
        _, p_pc_sw1, sw1_meta = run_step(
            make_part_case("snapshot", 1, 1e10, with_cycle=True, newton_max_it=12, newton_rtol=1e-12, relax=1.0, cpl_coeff=-500.0),
            OUT_DIR / f"{dev}_sep_picard_snapshot_sw1",
            expected_rc=0,
        )
        assert sw1_meta.get("picard_iterations") == 1, f"Expected 1 sweep, got {sw1_meta.get('picard_iterations')}"
        T_pc, p_pc, pc_meta = run_step(
            make_part_case("snapshot", 20, 1e-9, with_cycle=True, newton_max_it=12, newton_rtol=1e-12, relax=1.0, cpl_coeff=-500.0),
            OUT_DIR / f"{dev}_sep_picard_snapshot_conv",
            expected_rc=0,
        )
        assert pc_meta.get("picard_iterations") == 5, f"Expected 5 sweeps, got {pc_meta.get('picard_iterations')}"
        T_rb, p_rb, rb_meta = run_step(
            make_part_case("snapshot", 1, 1e-15, with_cycle=True, newton_max_it=12, newton_rtol=1e-12, relax=1.0, cpl_coeff=-500.0),
            OUT_DIR / f"{dev}_sep_picard_rollback",
            expected_rc=2,
        )

        R0_pc, _, _ = assemble_independent_q1(coords, elems, ess, T0_vec, p_pc, T0_vec, p_pc, True, False)
        R_fin_pc, _, _ = assemble_independent_q1(coords, elems, ess, T_pc, p_pc, T_pc, p_pc, True, False)
        R_fin_pc_acc, _, _ = assemble_independent_q1(coords, elems, ess, T_pc, p_acc, T_pc, p_acc, True, False)
        R_fin_pc_sw1, _, _ = assemble_independent_q1(coords, elems, ess, T_pc, p_pc_sw1, T_pc, p_pc_sw1, True, False)

        dev_out["snapshot_vs_accepted_separation"] = {
            "staggered_1step_snapshot": {
                "p_rel_diff_from_accepted": float(np.linalg.norm(p_st_snap - p_acc) / np.linalg.norm(p_acc)),
                "expected_snapshot_tangent_rel_err": err_st_snap,
                "swapped_accepted_mismatch": err_st_snap_wrong,
            },
            "staggered_1step_accepted": {
                "p_rel_diff_from_accepted": float(np.linalg.norm(p_st_acc - p_acc) / np.linalg.norm(p_acc)),
                "expected_accepted_tangent_rel_err": err_st_acc,
                "swapped_snapshot_mismatch": err_st_acc_wrong,
            },
            "picard_multisweep_snapshot": {
                "exit_code": pc_meta.get("exit_code"),
                "picard_iterations": pc_meta.get("picard_iterations"),
                "p_sw1_rel_diff_from_accepted": float(np.linalg.norm(p_pc_sw1 - p_acc) / np.linalg.norm(p_acc)),
                "p_final_rel_diff_from_sw1": float(np.linalg.norm(p_pc - p_pc_sw1) / np.linalg.norm(p_pc_sw1)),
                "p_final_rel_diff_from_accepted": float(np.linalg.norm(p_pc - p_acc) / np.linalg.norm(p_acc)),
                "nonlinear_rel_res_at_p_final_snapshot": float(np.linalg.norm(R_fin_pc) / np.linalg.norm(R0_pc)),
                "nonlinear_rel_res_if_stale_sw1": float(np.linalg.norm(R_fin_pc_sw1) / np.linalg.norm(R0_pc)),
                "nonlinear_rel_res_if_accepted": float(np.linalg.norm(R_fin_pc_acc) / np.linalg.norm(R0_pc)),
            },
            "rollback_on_unconverged_picard": {
                "exit_code": rb_meta.get("exit_code"),
                "p_restored_rel_diff_from_init": float(np.linalg.norm(p_rb - p_acc) / np.linalg.norm(p_acc)),
                "T_restored_rel_diff_from_init": float(np.linalg.norm(T_rb - T_init_raw) / np.linalg.norm(T_init_raw)),
            },
        }
        results[dev] = dev_out

    (OUT_DIR / "state_source_verification.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2), flush=True)


if __name__ == "__main__":
    main()
