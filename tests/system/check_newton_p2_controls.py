#!/usr/bin/env python3
"""Verify P2 Newton forcing term and lagged preconditioner reuse contracts."""
import argparse
import copy
import json
import pathlib
import subprocess
import yaml


def run_case(binary, case_path):
    return subprocess.run(
        [str(binary), str(case_path)],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=90,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--nexus", required=True)
    parser.add_argument("--case", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--device", default="cpu", choices=["cpu", "cuda"])
    args = parser.parse_args()

    out = pathlib.Path(args.output).resolve()
    out.mkdir(parents=True, exist_ok=True)
    base_nl = yaml.safe_load(pathlib.Path(args.case).read_text())
    base_nl["runtime"]["device"] = args.device
    base_nl["meshes"][0]["nx"] = 16
    base_nl["meshes"][0]["ny"] = 16
    base_nl["meshes"][0]["parallel"] = True
    base_nl["systems"][0]["assembly"] = "partial"
    base_nl["systems"][0]["solver"] = {
        "type": "gmres",
        "preconditioner": "lagged_diffusion",
        "relative_tolerance": 1.0e-11,
        "max_iterations": 400,
    }
    base_nl["solve"] = {
        "mode": "steady",
        "groups": [
            {
                "name": "coupled",
                "equations": ["heat"],
                "solve_mode": "nonlinear",
                "newton": {
                    "tangent": "analytic",
                    "relative_tolerance": 1.0e-11,
                    "absolute_tolerance": 1.0e-13,
                    "max_iterations": 40,
                },
            }
        ],
    }

    root = pathlib.Path(__file__).resolve().parents[2]
    linear_base = yaml.safe_load((root / "modules/diffusion/tests/mms.yaml").read_text())

    # 1. Negative schema & cross-option rejections via --inspect.
    bad_cases = [
        ("unknown_key", lambda c: c["solve"]["groups"][0]["newton"].update(forcing_typos=1)),
        ("bad_forcing", lambda c: c["solve"]["groups"][0]["newton"].update(forcing_term="bad_ew")),
        ("ew_param_on_const", lambda c: c["solve"]["groups"][0]["newton"].update(forcing_eta_initial=0.2)),
        ("eta_init_gt_max", lambda c: c["solve"]["groups"][0]["newton"].update(
            forcing_term="eisenstat_walker", forcing_eta_initial=0.8, forcing_eta_max=0.4)),
        ("alpha_oob", lambda c: c["solve"]["groups"][0]["newton"].update(
            forcing_term="eisenstat_walker", forcing_alpha=1.0)),
        ("gamma_oob", lambda c: c["solve"]["groups"][0]["newton"].update(
            forcing_term="eisenstat_walker", forcing_gamma=1.2)),
        ("reuse_lt_1", lambda c: c["solve"]["groups"][0]["newton"].update(preconditioner_reuse_solves=0)),
        ("eta_max_lt_rtol", lambda c: (
            c["systems"][0]["solver"].update(relative_tolerance=1.0e-2),
            c["solve"]["groups"][0]["newton"].update(forcing_term="eisenstat_walker", forcing_eta_max=1.0e-3),
        )),
        ("reuse_with_rebuild", lambda c: (
            c["systems"][0].setdefault("execution", {}).update(rebuild_preconditioner_each_step=True),
            c["solve"]["groups"][0]["newton"].update(preconditioner_reuse_solves=3),
        )),
    ]

    for name, mutate in bad_cases:
        card = copy.deepcopy(base_nl)
        card["output"] = {"directory": str(out / ("bad_" + name)), "file_visualization": {"enabled": False}}
        mutate(card)
        path = out / f"bad_{name}.yaml"
        path.write_text(yaml.safe_dump(card, sort_keys=False))
        proc = subprocess.run([args.nexus, str(path), "--inspect"],
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
        assert proc.returncode != 0, f"Expected failure for {name}, got 0:\n{proc.stdout}"

    lin_bad = copy.deepcopy(linear_base)
    lin_bad["output"] = {"directory": str(out / "bad_p2_on_linear"), "file_visualization": {"enabled": False}}
    lin_bad["solve"] = {
        "mode": "steady",
        "groups": [{
            "name": "coupled",
            "equations": ["MMS"],
            "solve_mode": "auto",
            "newton": {"forcing_term": "eisenstat_walker"},
        }],
    }
    lin_bad_path = out / "bad_p2_on_linear.yaml"
    lin_bad_path.write_text(yaml.safe_dump(lin_bad, sort_keys=False))
    proc = subprocess.run([args.nexus, str(lin_bad_path), "--inspect"],
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
    assert proc.returncode != 0, f"Expected failure for p2_on_linear, got 0:\n{proc.stdout}"

    # 2. End-to-end 6-step nonlinear transient: constant vs EW vs EW + pc_reuse=3.
    trans = copy.deepcopy(base_nl)
    trans["solve"]["mode"] = "transient"
    trans["time"] = {"initial": 0.0, "final": 0.6, "dt": 0.1, "max_steps": 10}
    trans["systems"][0]["equation"]["kernels"].append({
        "name": "storage",
        "type": "mass",
        "test_field": "temperature",
        "trial_field": "temperature",
        "time_derivative": True,
        "coefficient": 1.0,
    })
    # Perturb source slightly so Newton iterations occur every step.
    trans["systems"][0]["equation"]["kernels"][1]["coefficient"] = -2.5

    results = {}
    for label, newton_patch in [
        ("constant", {"forcing_term": "constant", "preconditioner_reuse_solves": 1}),
        ("ew", {
            "forcing_term": "eisenstat_walker",
            "forcing_eta_initial": 0.1,
            "forcing_eta_max": 0.9,
            "forcing_gamma": 0.9,
            "forcing_alpha": 2.0,
        }),
        ("ew_reuse3", {
            "forcing_term": "eisenstat_walker",
            "forcing_eta_initial": 0.1,
            "forcing_eta_max": 0.9,
            "forcing_gamma": 0.9,
            "forcing_alpha": 2.0,
            "preconditioner_reuse_solves": 3,
        }),
    ]:
        card = copy.deepcopy(trans)
        card["solve"]["groups"][0]["newton"].update(newton_patch)
        odir = out / f"{args.device}_{label}"
        card["output"] = {"directory": str(odir), "metrics": "metrics.json",
                          "file_visualization": {"enabled": False}}
        ypath = out / f"{args.device}_{label}.yaml"
        ypath.write_text(yaml.safe_dump(card, sort_keys=False))
        proc = run_case(args.nexus, ypath)
        assert proc.returncode == 0, f"{label} failed:\n{proc.stdout}"
        m = json.loads((odir / "metrics.json").read_text())
        sys_m = m["systems"]["coupled"]
        results[label] = {
            "linear_iterations": sys_m["linear_iterations"],
            "pc_builds": sys_m["operator_cache_builds"],
            "pc_hits": sys_m["operator_cache_hits"],
            "l2": sys_m.get("heat.accepted_conductivity_l2", sys_m.get("accepted_conductivity_l2")),
            "obs": sys_m,
        }

    lin_const = results["constant"]["linear_iterations"]
    lin_ew = results["ew"]["linear_iterations"]
    lin_reuse = results["ew_reuse3"]["linear_iterations"]
    assert lin_ew < lin_const, f"Expected EW linear_iterations ({lin_ew}) < constant ({lin_const})"
    assert results["ew_reuse3"]["pc_hits"] > 0, f"Expected operator_cache_hits > 0: {results['ew_reuse3']}"
    assert results["ew_reuse3"]["pc_builds"] < results["ew"]["pc_builds"], (
        f"Expected pc_builds drop with reuse=3: {results['ew_reuse3']} vs {results['ew']}"
    )

    k_const = results["constant"]["obs"].get("heat.accepted_conductivity_l2")
    k_ew = results["ew"]["obs"].get("heat.accepted_conductivity_l2")
    k_reuse = results["ew_reuse3"]["obs"].get("heat.accepted_conductivity_l2")
    if k_const is not None and k_ew is not None:
        assert abs(k_ew - k_const) <= 1e-9 * max(1.0, abs(k_const)), (k_ew, k_const)
        assert abs(k_reuse - k_const) <= 1e-9 * max(1.0, abs(k_const)), (k_reuse, k_const)

    (out / "summary.json").write_text(json.dumps({
        "device": args.device,
        "lin_const": lin_const,
        "lin_ew": lin_ew,
        "lin_reuse3": lin_reuse,
        "pc_builds_ew": results["ew"]["pc_builds"],
        "pc_builds_reuse3": results["ew_reuse3"]["pc_builds"],
        "pc_hits_reuse3": results["ew_reuse3"]["pc_hits"],
    }, indent=2))
    print(f"P2 controls passed ({args.device}): lin const={lin_const}, ew={lin_ew}, reuse3={lin_reuse}, "
          f"pc_builds ew={results['ew']['pc_builds']} reuse3={results['ew_reuse3']['pc_builds']} "
          f"hits={results['ew_reuse3']['pc_hits']}")


if __name__ == "__main__":
    main()
