#!/usr/bin/env bash
set -euo pipefail

dependency_smoke=$1
stokes_reference=$2
navier_policy=$3
stokes=$4
darcy=$5
stokes_case=$6
darcy_case=$7
mpiexec=$8
output=$9
stokes_sequence_case=${10}
mkdir -p "$output"

"$mpiexec" -n 1 "$dependency_smoke" | tee "$output/dependency-smoke.log"
"$mpiexec" -n 1 "$stokes_reference" | tee "$output/stokes-schur-reference.log"
"$mpiexec" -n 1 "$navier_policy" | tee "$output/navier-policy.log"

run_case() {
  local name=$1 executable=$2 case_file=$3 device=$4 assembly=$5
  shift 5
  "$mpiexec" -n 1 "$executable" "$case_file" --device "$device" "$assembly" --no-vis \
    "$@" \
    --output "$output/$name" --metrics metrics.json \
    >"$output/$name.stdout.log" 2>"$output/$name.stderr.log"
}
run_case stokes-cpu-full "$stokes" "$stokes_case" cpu --no-pa
run_case stokes-cpu-pa "$stokes" "$stokes_case" cpu --pa
run_case stokes-cuda-pa "$stokes" "$stokes_case" cuda --pa
run_case darcy-cpu-full "$darcy" "$darcy_case" cpu --no-pa

for level in 0 1 2; do
  run_case "stokes-sequence-full-r${level}" "$stokes" "$stokes_sequence_case" cpu --no-pa \
    --refine "stokes_mesh=${level}"
  run_case "stokes-sequence-pa-r${level}" "$stokes" "$stokes_sequence_case" cpu --pa \
    --refine "stokes_mesh=${level}"
  run_case "stokes-sequence-cuda-pa-r${level}" "$stokes" "$stokes_sequence_case" cuda --pa \
    --refine "stokes_mesh=${level}"
done

python3 - "$output" <<'PY'
import json, pathlib, sys
root = pathlib.Path(sys.argv[1])
cases = {name: json.loads((root / name / "metrics.json").read_text())
         for name in ("stokes-cpu-full", "stokes-cpu-pa", "stokes-cuda-pa", "darcy-cpu-full")}
summary = {}
for name, data in cases.items():
    system = next(iter(data["systems"].values()))
    assert system["pressure_policy_guard"] == 1, name
    assert system["pressure_capability_declared"] == 1, name
    if name.startswith("stokes"):
        assert system["pressure_lor_applicable"] == 0, name
        assert system["pressure_schur_exact"] == 0, name
        assert system["pressure_amg_applicable"] == 0, name
        assert system["stokes_velocity_amg_implemented"] == 1, name
        assert system["stokes_pressure_amg_implemented"] == 0, name
        assert system["stokes_pressure_lor_applicable"] == 0, name
        assert system["stokes_velocity_lor_implemented"] == 0, name
        assert system["stokes_pressure_mass_operator"] == 1, name
        assert system["stokes_pressure_mass_chebyshev_inverse"] == 1, name
    else:
        assert system["pressure_amg_applicable"] == 1, name
        assert system["pressure_lor_applicable"] == 0, name
        assert system["preconditioner_mass_inverse_schur"] == 1, name
    summary[name] = {
        key: system[key] for key in
        ("pressure_policy_guard", "pressure_schur_exact",
         "pressure_lor_applicable", "pressure_amg_applicable",
         "pressure_capability_declared")
    }
(root / "pressure-capabilities.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, sort_keys=True))

reference = []
for line in (root / "stokes-schur-reference.log").read_text().splitlines():
    if not line.startswith("cells="):
        continue
    values = dict(token.split("=", 1) for token in line.split())
    string_keys = {
        "velocity_family", "pressure_family", "quotient_constraint",
        "pressure_nullspace", "rhs_identity", "true_schur_operator", "pressure_mass_operator",
        "complete_diagonal_schur_operator", "legacy_full_diagonal_operator",
        "legacy_partial_diagonal_operator", "production_pressure_model",
        "production_pressure_inverse", "production_velocity_operator",
        "production_velocity_inverse", "stokes_pressure_lor_applicability",
        "stokes_velocity_lor_capability", "stokes_velocity_amg_capability",
        "stokes_pressure_amg_capability"}
    numeric = {key: float(value) for key, value in values.items()
               if key not in string_keys}
    numeric.update({key: values[key] for key in string_keys})
    reference.append(numeric)
assert len(reference) == 3
assert [int(row["cells"]) for row in reference] == [2, 4, 8]
for row in reference:
    cells = int(row["cells"])
    assert row["velocity_family"] == "H1"
    assert int(row["velocity_order"]) == 2
    assert int(row["velocity_components"]) == 2
    assert int(row["velocity_dofs"]) == 2 * (2 * cells + 1) ** 2
    assert row["pressure_family"] == "H1"
    assert int(row["pressure_order"]) == 1
    assert int(row["pressure_components"]) == 1
    assert int(row["pressure_dofs"]) == (cells + 1) ** 2
    assert row["quotient_constraint"] == "mass_weighted_mean_zero"
    assert row["pressure_nullspace"] == "constant_mode"
    assert row["rhs_identity"] == "manufactured_nonzero_velocity_pressure"
    assert row["manufactured_velocity_norm"] > 1.0e-8
    assert row["manufactured_pressure_norm"] > 1.0e-8
    assert row["velocity_rhs_norm"] > 1.0e-8
    assert row["pressure_rhs_norm"] > 1.0e-8
    assert row["true_schur_operator"] == "B_Ainv_Bt"
    assert row["legacy_full_diagonal_operator"] == "diag_B_diagAinv_Bt"
    assert row["legacy_partial_diagonal_operator"] == "diag_pressure_mass"
    assert row["production_pressure_model"] == "pressure_mass"
    assert row["production_pressure_inverse"] == "pressure_mass_quotient_chebyshev5"
    assert row["production_velocity_operator"] == "Q2_vector_diffusion"
    assert row["production_velocity_inverse"] == "component_boomeramg8"
    assert row["stokes_pressure_lor_applicability"] == "not_applicable"
    assert row["stokes_velocity_lor_capability"] == "not_implemented"
    assert row["stokes_velocity_amg_capability"] == "implemented"
    assert row["stokes_pressure_amg_capability"] == "not_implemented"
    assert 0.9 <= row["pressure_mass_generalized_eigenvalue_min"]
    assert row["pressure_mass_generalized_eigenvalue_max"] <= 5.0
    assert row["pressure_mass_condition_estimate"] <= 5.0
    assert row["legacy_full_diagonal_condition_estimate"] <= 15.0
    assert row["legacy_partial_diagonal_condition_estimate"] <= 18.0
    assert row["pressure_mass_schur_minres_iterations"] <= 16
    assert row["production_pressure_model_schur_minres_iterations"] <= 16
mass_conditions = [row["pressure_mass_condition_estimate"] for row in reference]
assert max(mass_conditions) / min(mass_conditions) <= 1.15
velocity_jacobi_conditions = [row["velocity_jacobi_condition_estimate"] for row in reference]
velocity_jacobi_iterations = [row["velocity_jacobi_cg_iterations"] for row in reference]
assert velocity_jacobi_conditions[-1] > 2.0 * velocity_jacobi_conditions[0]
assert velocity_jacobi_iterations[-1] > velocity_jacobi_iterations[0]
(root / "stokes-schur-qualification.json").write_text(
    json.dumps(reference, indent=2) + "\n")

sequence = []
expected_preconditioners = {
    "full": "velocity_diffusion_component_boomeramg8_pressure_mass_quotient_chebyshev5",
    "pa": "velocity_diffusion_component_boomeramg8_pressure_mass_quotient_chebyshev5",
    "cuda-pa": "velocity_diffusion_component_boomeramg8_pressure_mass_quotient_chebyshev5",
}
for assembly in ("full", "pa", "cuda-pa"):
    for level in range(3):
        name = f"stokes-sequence-{assembly}-r{level}"
        data = json.loads((root / name / "metrics.json").read_text())
        system = data["systems"]["stokes"]
        assert system["preconditioner"] == expected_preconditioners[assembly]
        assert system["pressure_amg_applicable"] == 0
        assert system["pressure_lor_applicable"] == 0
        assert system["pressure_policy_guard"] == 1
        assert system["stokes_velocity_amg_applied"] == 1
        assert system["stokes_velocity_amg_diagnostic_solve"] == 1
        assert system["stokes_velocity_amg_vcycles"] == 8
        assert system["stokes_pressure_mass_chebyshev_inverse"] == 1
        assert system["stokes_pressure_mass_chebyshev_order"] == 5
        assert system["stokes_pressure_mass_quotient_projection_applied"] == 1
        assert system["stokes_pressure_auxiliary_assembled"] == 0
        cells = 2 * 2 ** level
        assert system["stokes_velocity_family_h1"] == 1
        assert system["stokes_velocity_order"] == 2
        assert system["stokes_velocity_dofs"] == 2 * (2 * cells + 1) ** 2
        assert system["stokes_pressure_family_h1"] == 1
        assert system["stokes_pressure_order"] == 1
        assert system["stokes_pressure_dofs"] == (cells + 1) ** 2
        assert system["stokes_cells_per_direction"] == cells
        assert system["stokes_cell_count"] == cells ** 2
        assert system["stokes_quotient_mass_weighted_mean_zero"] == 1
        assert system["stokes_constant_pressure_nullspace"] == 1
        assert system["stokes_rhs_manufactured_nonzero_velocity_pressure"] == 1
        assert system["stokes_manufactured_velocity_norm"] > 1.0e-8
        assert system["stokes_manufactured_pressure_norm"] > 1.0e-8
        assert system["stokes_velocity_rhs_norm"] > 1.0e-8
        assert system["stokes_pressure_rhs_norm"] > 1.0e-8
        assert system["stokes_velocity_relative_error"] <= 1.0e-7
        assert system["stokes_pressure_quotient_relative_error"] <= 1.0e-7
        assert abs(system["stokes_pressure_mass_weighted_mean"]) <= 1.0e-12
        assert system["stokes_primary_velocity_diffusion"] == 1
        assert system["stokes_primary_divergence"] == 1
        assert system["stokes_auxiliary_velocity_same_q2_diffusion"] == 1
        assert system["stokes_auxiliary_pressure_same_q1_mass"] == 1
        assert system["stokes_primary_operator_partial_apply"] == int(assembly != "full")
        assert system["stokes_velocity_auxiliary_assembled"] == int(assembly != "full")
        assert system["stokes_velocity_amg_cg_iterations"] <= 20
        assert system["stokes_velocity_amg_cg_residual_norm"] <= 1.0e-9
        assert system["linear_iterations"] <= 400
        sequence.append({"case": name, "refinement": level,
                         "mode": assembly,
                         "assembly": system["assembly"],
                         "preconditioner": system["preconditioner"],
                         "velocity_dofs": system["stokes_velocity_dofs"],
                         "pressure_dofs": system["stokes_pressure_dofs"],
                         "cells_per_direction": system["stokes_cells_per_direction"],
                         "quotient": "mass_weighted_mean_zero",
                         "rhs": "manufactured_nonzero_velocity_pressure",
                         "primary_velocity_operator": "Q2_vector_diffusion",
                         "primary_coupling_operator": "Q2_Q1_divergence",
                         "auxiliary_velocity_operator": "same_Q2_vector_diffusion",
                         "auxiliary_pressure_operator": "same_Q1_pressure_mass",
                         "velocity_amg_cg_iterations": system["stokes_velocity_amg_cg_iterations"],
                         "velocity_amg_cg_residual_norm": system["stokes_velocity_amg_cg_residual_norm"],
                         "linear_iterations": system["linear_iterations"],
                         "block_residual_norm": system["block_residual_norm"],
                         "velocity_relative_error": system["stokes_velocity_relative_error"],
                         "pressure_quotient_relative_error": system["stokes_pressure_quotient_relative_error"],
                         "pressure_mass_weighted_mean": system["stokes_pressure_mass_weighted_mean"]})
fine_iterations = {row["mode"]: row["linear_iterations"]
                   for row in sequence if row["refinement"] == 2}
assert fine_iterations["full"] <= 0.6 * 208
assert fine_iterations["pa"] <= 0.6 * 252
assert fine_iterations["cuda-pa"] <= 140
(root / "stokes-production-minres-sequence.json").write_text(
    json.dumps(sequence, indent=2) + "\n")

gate = {
    "pressure_condition_max": 5.0,
    "pressure_condition_growth_ratio_max": 1.15,
    "pressure_schur_iterations_max": 16,
    "velocity_amg_iterations_max": 12,
    "block_iterations_max": 40,
    "block_growth_ratio_max": 3.0,
}
by_mode = {mode: [row for row in sequence if row["mode"] == mode]
           for mode in ("full", "pa", "cuda-pa")}
block_gate = all(
    max(row["linear_iterations"] for row in rows) <= gate["block_iterations_max"] and
    max(row["linear_iterations"] for row in rows) /
        min(row["linear_iterations"] for row in rows) <= gate["block_growth_ratio_max"]
    for rows in by_mode.values())
pressure_gate = (
    max(mass_conditions) <= gate["pressure_condition_max"] and
    max(mass_conditions) / min(mass_conditions) <= gate["pressure_condition_growth_ratio_max"] and
    max(row["pressure_mass_schur_minres_iterations"] for row in reference) <=
        gate["pressure_schur_iterations_max"])
velocity_gate = max(
    row["velocity_amg_cg_iterations"] for row in sequence) <= gate["velocity_amg_iterations_max"]
qualified = pressure_gate and velocity_gate and block_gate
decision = {
    "status": "mesh_independent_qualified" if qualified else "not_mesh_independent",
    "qualified": qualified,
    "gate": gate,
    "pressure_gate": pressure_gate,
    "velocity_gate": velocity_gate,
    "block_gate": block_gate,
    "reference_cells": [2, 4, 8],
    "production_cells": [2, 4, 8],
    "velocity_space": "H1_Q2_vector",
    "pressure_space": "H1_Q1_scalar",
    "quotient": "mass_weighted_mean_zero_constant_nullspace",
    "rhs": "manufactured_nonzero_velocity_pressure",
    "preconditioner": expected_preconditioners["full"],
}
(root / "pressure-service-decision.json").write_text(json.dumps(decision, indent=2) + "\n")
print(json.dumps(decision, sort_keys=True))
PY

if rg -n '#include[[:space:]]*[<"]_hypre|\b_hypre_[A-Z]' \
    framework modules apps --glob '!framework/src/compat/hypre_compat.cpp' >"$output/private-api-scan.log"; then
  echo "private HYPRE API escaped the compatibility layer" >&2
  exit 1
fi
printf '%s\n' 'private_hypre_api_outside_compat=0' >"$output/private-api-scan.log"
