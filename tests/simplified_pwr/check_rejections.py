#!/usr/bin/env python3
"""Public-input rejection qualification, retaining each complete case and log."""
import argparse, copy, hashlib, json, pathlib, subprocess, yaml
from make_inputs import case
p=argparse.ArgumentParser();p.add_argument('--exe',required=True);p.add_argument('--output',required=True);a=p.parse_args()
exe=pathlib.Path(a.exe).resolve();out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True)
identity=hashlib.sha256(exe.read_bytes()).hexdigest();rows=[]
base=case(2,True)
def run(name,d,expected):
    directory=out/name;directory.mkdir(exist_ok=True);d['output']['directory']=str(directory/'run')
    path=directory/'input.yaml';path.write_text(yaml.safe_dump(d,sort_keys=False))
    r=subprocess.run([str(exe),str(path),'--no-vis','--no-file-vis'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=60)
    (directory/'run.log').write_text(r.stdout)
    row=dict(name=name,returncode=r.returncode,expected=expected,executable_sha256=identity,input_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    row['passed']=r.returncode!=0 and expected.lower() in r.stdout.lower();rows.append(row)
    if name=='outlet-backflow':row['passed'] &= 'position=(' in r.stdout and 'element=' in r.stdout
    (out/'summary.json').write_text(json.dumps(rows,indent=2));assert row['passed'],name+': '+r.stdout[-1800:]
def changed(name,edit,expected,source=base):
    d=copy.deepcopy(source);edit(d);run(name,d,expected)
changed('unknown-physics-parameter',lambda d:d['systems'][3]['equation']['kernels'][1]['parameters'].update(ignored_alpha=1.),'Unknown')
changed('missing-bound-temperature',lambda d:d['systems'][3]['equation']['kernels'][0]['material_state'].clear(),'binding')
changed('wrong-temperature-unit',lambda d:d['systems'][3]['equation']['kernels'][0]['material_state']['temperature'].update(unit='Pa'),'unit')
changed('zero-resistance',lambda d:d['systems'][2]['equation']['kernels'][0]['parameters'].update(resistance=0.),'range')
changed('unknown-preconditioner',lambda d:d['systems'][0]['solver'].update(preconditioner='silently_ignore_me'),'preconditioner')
changed('invalid-group-monitor',lambda d:d['solve']['groups'][0]['newton'].update(print_level=2),'print_level must be 0 or 1')
changed('fractional-equation-monitor',lambda d:d['systems'][0]['execution'].update(newton_print_level=.5),'invalid range')
changed('wrong-field-scale-layout',lambda d:d['systems'][0]['execution'].update(field_scales=[1.,2.]),'layout')
changed('wrong-pressure-space',lambda d:d['fields'][2].update(family='RT',order=0),'space/component mismatch')
changed('invalid-material-interval',lambda d:d['fields'][4].update(initial_value=700.),'affine local source')
changed('unknown-integration-rule',lambda d:d['systems'][4]['equation']['kernels'][0].update(integration_rule='unused_rule'),'integration_rule')
changed('nodal-explicit-order',lambda d:d['systems'][4]['equation']['kernels'][0].update(integration_order=8),'nodal')
changed('functional-storage-misuse',lambda d:d['systems'][3]['equation']['observables'][1].update(time_derivative=True),'storage contribution')
transient=case(2,True,True)
changed('unsupported-local-bdf2',lambda d:[s['execution'].update(bdf_order=2) for s in d['systems']],'BDF1 only',transient)
changed('accepted-as-new-storage',lambda d:d['systems'][2]['equation']['kernels'][-1]['material_state']['temperature'].update(time_level='accepted'),'Current/Snapshot',transient)
changed('unknown-pseudo-control',lambda d:d['time']['pseudo_steady'].update(fake_stop=True),'Unknown',transient)
changed('negative-pseudo-step-bound',lambda d:d['time']['pseudo_steady'].update(min_dt=-1.),'positive',transient)
def backflow(d):
    # Uniform p without the declared pressure initialization gives downward G.
    # Suppress only the inlet diagnostic to exercise rejection at the outlet.
    d['solve'].pop('initialize')
    obs=d['systems'][4]['equation']['observables']
    d['systems'][4]['equation']['observables']=[x for x in obs if x['name']!='energy_inlet']
changed('outlet-backflow',backflow,'Nonfinite response observation: fluid.energy_outlet')
assert hashlib.sha256(exe.read_bytes()).hexdigest()==identity,'Executable changed during rejection qualification'
print(f'{len(rows)} public-input rejection cases passed')
