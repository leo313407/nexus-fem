#!/usr/bin/env bash
set -euo pipefail

interface_test=$1
three_system=$2
case_file=$3
mpiexec=$4
output=$5
mkdir -p "$output"

"$mpiexec" -n 1 "$interface_test" --device cpu | tee "$output/interface-cpu.log"
"$mpiexec" -n 1 "$interface_test" --device cuda | tee "$output/interface-cuda.log"

run_case() {
  local name=$1 device=$2 assembly=$3
  "$mpiexec" -n 1 "$three_system" "$case_file" --device "$device" "$assembly" --no-vis \
    --output "$output/$name" --metrics metrics.json \
    >"$output/$name.stdout.log" 2>"$output/$name.stderr.log"
}
run_case cpu-full cpu --no-pa
run_case cpu-pa cpu --pa
run_case cuda-pa cuda --pa

python3 - "$output" <<'PY'
import json, math, pathlib, sys
root = pathlib.Path(sys.argv[1])
data = {name: json.loads((root / name / "metrics.json").read_text())
        for name in ("cpu-full", "cpu-pa", "cuda-pa")}
for name, metrics in data.items():
    neutron = metrics["systems"]["neutron"]
    heat = metrics["systems"]["heat"]
    assert neutron["assembly"] == ("full" if name == "cpu-full" else "partial"), name
    assert heat["material.coupled_quadrature_source"] == 1, name
    expected_device = 1 if name == "cuda-pa" else 0
    # The standalone interface fixture above verifies refreshed physical values
    # on CPU and CUDA; removed module aliases are not execution evidence.
    assert heat["material.coupled_source_device_update"] == expected_device, name
for system, key in (("neutron", "field_global_true_l2_norm"),
                    ("heat", "field_global_true_l2_norm")):
    reference = data["cpu-full"]["systems"][system][key]
    for name in ("cpu-pa", "cuda-pa"):
        value = data[name]["systems"][system][key]
        assert math.isclose(value, reference, rel_tol=2e-7, abs_tol=2e-10), (system, name, reference, value)
summary = {
    name: {system: data[name]["systems"][system]["field_global_true_l2_norm"]
           for system in ("neutron", "heat")}
    for name in data
}
(root / "coefficient-consistency.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, sort_keys=True))
PY
