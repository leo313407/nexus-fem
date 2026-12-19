#!/usr/bin/env python3
"""Extract the nine non-overlapping solve-time categories from a profiled NEXUS metrics.json file.

Categories:
  - Directly timed: pc_apply_s (newton/linear.preconditioner_apply), pc_setup_s, obs_commit_s
  - Parent-minus-child / derived: pc_assembly_s, fe_s, material_s, jvp_dispatch_s, krylov_reductions_s
  - Residual / unattributed: gmres_other_unattributed_s = max(0, profiled_solve_s - accounted)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def extract_categories(metrics: dict) -> dict:
    ps = metrics.get("phase_seconds", {})
    phase_solve_s = float(ps.get("solve", 0.0))
    phase_init_steady_s = float(ps.get("initial_steady", 0.0))
    perf = metrics.get("performance", {})
    scopes = perf.get("scopes", perf)
    solve_s = (
        float(scopes["solve"]["seconds"])
        if isinstance(scopes.get("solve"), dict) and "seconds" in scopes["solve"]
        else (phase_solve_s + phase_init_steady_s)
    )

    solve_scopes = {
        k: v for k, v in scopes.items()
        if isinstance(v, dict)
        and "seconds" in v
        and ".initial_consistency/" not in k
        and not k.startswith("setup")
        and not k.startswith("startup")
        and not k.startswith("initial_boundaries")
        and k != "declaration"
    }

    def gsum(pred) -> float:
        return sum(float(v["seconds"]) for k, v in solve_scopes.items() if pred(k))

    fe_interp = gsum(lambda k: k.endswith(".quadrature.interpolate"))
    fe_integ = gsum(lambda k: k.endswith(".quadrature.integrate"))
    fe_raw = fe_interp + fe_integ
    mat_apply = gsum(
        lambda k: k.endswith(".material.linearization_apply")
        or k.endswith(".material.compiled_product")
        or k.endswith(".point_response")
    )
    mat_build = gsum(lambda k: k.endswith(".material.linearization_build"))

    tangent = gsum(lambda k: k.endswith(".newton.tangent_apply"))
    action_lin = gsum(lambda k: k.endswith(".linear.action") or k.endswith(".equation.action"))
    res_s = gsum(lambda k: k.endswith(".equation.residual"))
    jvp_res_outer = (tangent if tangent > 0 else action_lin) + res_s

    pc_build = gsum(lambda k: k.endswith(".equation.preconditioner_build"))
    pc_setup = min(pc_build, gsum(lambda k: k.endswith(".ilu.setup") or k.endswith(".hypre.amg_setup")))
    pc_asm = max(0.0, pc_build - pc_setup)

    pc_apply = gsum(lambda k: k.endswith(".newton.preconditioner_apply") or k.endswith(".linear.preconditioner_apply"))
    if pc_apply == 0.0:
        pc_apply = gsum(lambda k: k.endswith(".ilu.apply") or k.endswith(".hypre.amg_apply"))

    krylov_red = gsum(lambda k: k.endswith(".reduction.krylov_dot") or k.endswith(".reduction.scaled_norm"))

    obs_out = gsum(lambda k: k.endswith(".output_observation"))
    obs_raw = gsum(lambda k: k.endswith(".observation"))
    obs_post = obs_out if obs_out > 0 else obs_raw
    obs_commit = obs_post + gsum(
        lambda k: k.endswith(".transaction.capture")
        or k.startswith("state.")
        or k.startswith("lifecycle.commit")
    )

    fe_mat_rescaled = False
    if fe_raw + mat_apply <= jvp_res_outer:
        fe_s = fe_raw
        material_s = mat_apply + min(mat_build, max(0.0, jvp_res_outer - fe_raw - mat_apply))
        jvp_dispatch = max(0.0, jvp_res_outer - fe_s - material_s)
    elif fe_raw + mat_apply > 0.0:
        fe_mat_rescaled = True
        scale = jvp_res_outer / (fe_raw + mat_apply)
        fe_s = fe_raw * scale
        material_s = mat_apply * scale
        jvp_dispatch = 0.0
    else:
        fe_s, material_s, jvp_dispatch = 0.0, 0.0, 0.0

    non_other = fe_s + material_s + jvp_dispatch + pc_asm + pc_setup + pc_apply + krylov_red + obs_commit
    if non_other > solve_s:
        obs_commit = max(0.0, obs_commit - (non_other - solve_s))
    accounted = fe_s + material_s + jvp_dispatch + pc_asm + pc_setup + pc_apply + krylov_red + obs_commit
    other = max(0.0, solve_s - accounted)

    return {
        "profiled_solve_s": solve_s,
        "fe_s": fe_s,
        "material_s": material_s,
        "jvp_dispatch_s": jvp_dispatch,
        "pc_assembly_s": pc_asm,
        "pc_setup_s": pc_setup,
        "pc_apply_s": pc_apply,
        "krylov_reductions_s": krylov_red,
        "obs_commit_s": obs_commit,
        "gmres_other_unattributed_s": other,
        "fe_mat_rescaled": fe_mat_rescaled,
        "sum_check_s": accounted + other,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract 9 non-overlapping solve-time categories from metrics.json.")
    parser.add_argument("metrics_json", type=Path, help="Path to profiled NEXUS metrics.json")
    args = parser.parse_args()
    data = json.loads(args.metrics_json.read_text(encoding="utf-8"))
    print(json.dumps(extract_categories(data), indent=2))


if __name__ == "__main__":
    main()
