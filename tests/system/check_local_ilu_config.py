#!/usr/bin/env python3
"""Public ILU schema rejects misspellings and non-executing combinations."""
import argparse
import copy
import json
import pathlib
import subprocess
import yaml

p = argparse.ArgumentParser()
p.add_argument('--binary', required=True)
p.add_argument('--output', required=True)
a = p.parse_args()
root = pathlib.Path(__file__).resolve().parents[2]
out = pathlib.Path(a.output).resolve()
out.mkdir(parents=True, exist_ok=True)
base = yaml.safe_load((root/'modules/diffusion/tests/mms.yaml').read_text())
base['meshes'][0]['parallel'] = True
base['systems'][0]['solver'].update(type='gmres', preconditioner='local_ilu')
records = []
cases = [
    ('default', {}, None),
    ('iterative', dict(fill_level=0, reordering='none', triangular_solve='iterative', lower_iterations=3, upper_iterations=7), None),
    ('unknown', dict(fill_leveel=0), 'fill_leveel'),
    ('fill', dict(fill_level=-1), 'invalid fill'),
    ('ordering', dict(reordering='unknown'), 'invalid fill'),
    ('triangular', dict(triangular_solve='unknown'), 'invalid fill'),
    ('count', dict(triangular_solve='iterative', lower_iterations=0), 'invalid fill'),
    ('unused-count', dict(lower_iterations=3), 'iteration counts require'),
    ('wrong-pc', dict(fill_level=0), 'requires preconditioner'),
    ('unknown-solver', {}, 'unknown_option'),
]
for name, options, error in cases:
    card = copy.deepcopy(base)
    solver = card['systems'][0]['solver']
    solver['local_ilu'] = options
    if name == 'wrong-pc': solver['preconditioner'] = 'auto'
    if name == 'unknown-solver': solver['unknown_option'] = 1
    path = out/(name+'.yaml')
    path.write_text(yaml.safe_dump(card, sort_keys=False))
    proc = subprocess.run([a.binary, str(path), '--inspect'], text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
    (out/(name+'.log')).write_text(proc.stdout)
    assert (proc.returncode == 0 if error is None else proc.returncode != 0 and error in proc.stdout), (name, proc.stdout)
    records.append(dict(name=name, returncode=proc.returncode, expected_error=error))
(out/'summary.json').write_text(json.dumps(dict(passed=True, cases=records), indent=2))
