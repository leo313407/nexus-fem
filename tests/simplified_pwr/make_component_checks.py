#!/usr/bin/env python3
"""Pressure analytic solution and prescribed-source heat/flow inputs."""
from pathlib import Path
import yaml
from make_inputs import case,FLOW,EPS,OUTLET_PRESSURE
out=Path(__file__).resolve().parents[2]/'examples/simplified-pwr/validation'
def write(d,name):
 d['output']['directory']='results/simplified-pwr/'+name
 (out/(name+'.yaml')).write_text(yaml.safe_dump(d,sort_keys=False))
d=case(25,grouped_picard=False);d['systems']=[d['systems'][2]];d['solve']['initialize']=[]
for f in d['fields']:
 if f['name'] in ['Ts','Tf']:f['initial_value']=563.15
rho=598.24+2.93*290-.00836*290**2
expression=f'{OUTLET_PRESSURE:.17g}+({9.81*rho+FLOW["resistance"]*rho*5/EPS:.17g})*(3-y)'
d['systems'][0]['equation']['observables'].append(dict(name='error',type='l2_error',test_field='p',parameters=dict(expression=expression)))
write(d,'pressure-constant')
for heat in [0.,5e6]:
 d=case(25,grouped_picard=False);d['systems']=d['systems'][2:]
 for f in d['fields']:
  if f['name'] in ['phi','C']:f['initial_value']=0.
  if f['name'] in ['Ts','Tf']:f['initial_value']=563.15
 solid=d['systems'][1];solid['equation']['kernels']=solid['equation']['kernels'][:2]
 solid['equation']['kernels'].append(dict(name='prescribed_heat',type='source',test_field='Ts',coefficient=heat))
 solid['equation']['observables']=[o for o in solid['equation']['observables'] if o['name']!='power']
 write(d,f'heat-{heat:g}')
