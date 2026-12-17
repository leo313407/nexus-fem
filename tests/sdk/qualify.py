#!/usr/bin/env python3
"""Run author qualifications against independently built installed-SDK consumers."""
import argparse
import hashlib
import json
import os
import pathlib
import subprocess
import sys
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
for name in ("tutorial", "neutron", "fixtures", "advanced", "sources", "output"):
    parser.add_argument("--" + name, required=True, type=pathlib.Path)
parser.add_argument("--devices", nargs="+", default=["cpu", "cuda"])
parser.add_argument("--ranks", nargs="+", type=int, default=[1, 2])
args = parser.parse_args()
scripts = pathlib.Path(__file__).resolve().parents[1] / "system"
args.output.mkdir(parents=True, exist_ok=True)
output = pathlib.Path(tempfile.mkdtemp(prefix="run-", dir=args.output.resolve()))
sources = args.sources.resolve()
binaries = {key: getattr(args, key).resolve() for key in ("tutorial", "neutron", "fixtures", "advanced")}
identities = {key: hashlib.sha256(path.read_bytes()).hexdigest() for key, path in binaries.items()}
records = []
print("evidence_directory=" + str(output), flush=True)


def run(name, script, binary, device, ranks, extra):
    command = [sys.executable, str(scripts / script), "--binary", str(binaries[binary]),
               "--output", str(output / name), "--device", device, "--ranks", str(ranks)] + extra
    with (output / (name + ".log")).open("w") as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, timeout=900)
    records.append({"name": name, "command": command, "returncode": result.returncode})
    (output / "summary.json").write_text(json.dumps({"programs": identities, "runs": records}, indent=2))
    print(name, "passed" if result.returncode == 0 else "FAILED", flush=True)


for device in args.devices:
    for ranks in args.ranks:
        suffix = f"-{device}-{ranks}"
        tutorial = ["--examples", str(sources / "tutorial")]
        for name, script in (("kernel-material", "check_authoring.py"),
                             ("scalar-function", "check_scalar_authoring.py"),
                             ("boundary-rt", "check_boundary_authoring.py"),
                             ("complete-exchange", "check_complete_authoring.py")):
            run(name + suffix, script, "tutorial", device, ranks, tutorial)
        run("missing-derivative" + suffix, "check_authoring.py", "fixtures", device, ranks,
            tutorial + ["--fixtures"])
        run("state-version" + suffix, "check_scalar_authoring.py", "fixtures", device, ranks,
            tutorial + ["--fixtures"])
        run("neutron" + suffix, "check_neutron_contract.py", "neutron", device, ranks,
            ["--external", "--example", str(sources / "neutron/two-group.yaml")])
        for name, script, case in (("equation", "check_equation_contract.py", "case.yaml"),
                                   ("material-response", "check_material_response.py", "material.yaml"),
                                   ("lifecycle", "check_external_lifecycle.py", "lifecycle.yaml")):
            # The advanced project's own CTest already runs these two CPU/1 cases.
            if device == "cpu" and ranks == 1 and name != "lifecycle":
                continue
            run(name + suffix, script, "advanced", device, ranks,
                ["--case", str(sources / "advanced" / case)])

for key, path in binaries.items():
    if hashlib.sha256(path.read_bytes()).hexdigest() != identities[key]:
        raise RuntimeError("Program changed during qualification: " + key)
failed = [row["name"] for row in records if row["returncode"]]
print(json.dumps({"qualifications": len(records), "failed": failed}))
raise SystemExit(bool(failed))
