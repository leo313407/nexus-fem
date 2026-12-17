#!/usr/bin/env python3
"""Actual YAML error observers: analytic norms, integration controls and rejection."""
import argparse
import copy
import hashlib
import json
import math
import pathlib
import subprocess
import tempfile

p = argparse.ArgumentParser()
p.add_argument('--binary', required=True)
p.add_argument('--device', required=True)
p.add_argument('--ranks', type=int, required=True)
p.add_argument('--output', required=True)
a = p.parse_args()
root = pathlib.Path(a.output).resolve()
root.mkdir(parents=True, exist_ok=True)
out = pathlib.Path(tempfile.mkdtemp(prefix='run-', dir=root))
binary = pathlib.Path(a.binary).resolve()
identity = hashlib.sha256(binary.read_bytes()).hexdigest()
records = []
base = {
    'case_version': 3, 'modules': ['darcy'],
    'meshes': [{'name': 'mesh', 'nx': 4, 'ny': 4, 'parallel': a.ranks > 1}],
    'fields': [dict(name='s', mesh='mesh', family='H1', order=1),
               dict(name='u', mesh='mesh', family='RT', order=1),
               dict(name='p', mesh='mesh', family='L2', order=1)],
    'systems': [{'name': 'equation', 'type': 'composed',
                 'equation': {
                     'fields': ['s', 'u', 'p'],
                     'kernels': [
                         dict(name='mass', type='mass', test_field='s', trial_field='s'),
                         dict(name='load', type='source', test_field='s', parameters={'expression': '1+x'}),
                         dict(name='resistance', type='vector_mass', test_field='u', trial_field='u'),
                         dict(name='divergence', type='divergence', test_field='p', trial_field='u', scale=-1),
                         dict(name='gradient', type='divergence', test_field='p', trial_field='u', scale=-1, transpose=True),
                         dict(name='force', type='vector_source', test_field='u', parameters={'expression_x': '1+x', 'expression_y': '2-y'})],
                     'boundary_conditions': [dict(name='flux', type='normal_flux', field='u', parameters={'expression_x': '1+x', 'expression_y': '2-y'})],
                     'zero_mean_fields': ['p'], 'saddle_blocks': [dict(primary='u', multiplier='p')],
                     'observables': [
                         dict(name='scalar_absolute', type='l2_error', test_field='s', parameters={'expression': '1+2*x'}),
                         dict(name='scalar_relative', type='l2_error', test_field='s', parameters={'expression': '1+2*x', 'relative': True}),
                         dict(name='vector_absolute', type='vector_l2_error', test_field='u', parameters={'expression_x': '2+x', 'expression_y': '1+y'}),
                         dict(name='vector_relative', type='vector_l2_error', test_field='u', parameters={'expression_x': '2+x', 'expression_y': '1+y', 'relative': True}),
                         dict(name='divergence_error', type='div_l2_error', test_field='u')]},
                 'solver': {'type': 'fgmres', 'relative_tolerance': 1e-12, 'absolute_tolerance': 1e-13, 'max_iterations': 1000}}],
    'solve': {'mode': 'steady'}, 'visualization': {'enabled': False}}

def run(name, case, expected=None, env=None):
    path = out / (name + '.json')
    path.write_text(json.dumps(case, indent=2))
    dest = out / name
    cmd = [str(binary), str(path), '--device', a.device, '--no-vis', '--no-file-vis', '--output', str(dest)]
    if a.ranks > 1:
        cmd = ['/usr/local/mpich/bin/mpiexec', '-n', str(a.ranks)] + cmd + ['--device-policy', 'round_robin_shared']
    result = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60, env=env)
    (out / (name + '.log')).write_text(result.stdout)
    record = dict(name=name, command=cmd, returncode=result.returncode, expected_error=expected)
    records.append(record)
    (out / 'summary.json').write_text(json.dumps(dict(program_sha256=identity, runs=records), indent=2))
    if expected:
        assert result.returncode != 0 and expected in result.stdout, (name, result.stdout)
        return
    assert result.returncode == 0, (name, result.stdout)
    m = json.loads((dest / 'metrics.json').read_text())['systems']['equation']
    expected_values = dict(scalar_absolute=math.sqrt(1/3), scalar_relative=1/math.sqrt(13),
                           vector_absolute=math.sqrt(4/3), vector_relative=math.sqrt(2/13), divergence_error=0.)
    for key, value in expected_values.items():
        assert math.isfinite(m[key]) and abs(m[key]-value) < 2e-9, (name, key, m[key], value)
        assert m['observations.' + key + '.evaluations'] == 1, (name, key, m)
    print(name, 'passed', flush=True)

run('default', base)
for order in [-1, -2, 8]:
    c = copy.deepcopy(base)
    for observation in c['systems'][0]['equation']['observables'][:4]:
        observation['parameters']['integration_order'] = order
    run('order-' + str(order), c)
for kind, index in [('scalar', 1), ('vector', 3)]:
    c = copy.deepcopy(base)
    c['systems'][0]['equation']['observables'][index]['parameters'] = (
        {'expression': '0', 'relative': True} if kind == 'scalar' else {'value': [0, 0], 'relative': True})
    run(kind + '-zero-reference', c, 'reference norm is zero')
    for order in [-3, 2.5]:
        c = copy.deepcopy(base)
        c['systems'][0]['equation']['observables'][index]['parameters']['integration_order'] = order
        run(kind + '-invalid-order-' + str(order), c, 'integration_order must be')
assert hashlib.sha256(binary.read_bytes()).hexdigest() == identity
print('YAML scalar/vector/divergence errors passed:', len(records), 'evidence:', out)
