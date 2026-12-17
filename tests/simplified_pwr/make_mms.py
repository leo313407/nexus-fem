#!/usr/bin/env python3
from make_inputs import case,binding,state,FLOW,EPS,EXCHANGE,OUTLET_PRESSURE
from pathlib import Path
import copy,yaml
out=Path(__file__).resolve().parents[2]/'examples/simplified-pwr/validation'
def write(d,name):
 for f in d['fields']:
  if 'initial_function' in f:f.pop('initial_value',None)
 d['output']['directory']='results/homogenized-pwr/'+name
 (out/(name+'.yaml')).write_text(yaml.safe_dump(d,sort_keys=False))
for order in [1,2]:
 for n in [4,8,16]:
  d=case(n,grouped_picard=False);d['systems']=[d['systems'][2]];d['solve']['initialize']=[];d['systems'][0]['solver']['relative_tolerance']=1e-15;d['systems'][0]['solver']['max_iterations']=3000
  for f in d['fields']:
   if f['name']=='p':f['order']=order
   if f['name']=='Tf':f['initial_function']='manufactured_temperature'
  d['coefficients'].append(dict(name='manufactured_temperature',type='AffineTemperature',parameters=dict(offset=563.15,x_slope=2.,z_slope=5.)))
  a='(290+2*x)';r0=f'(598.24+2.93*{a}-0.00836*{a}^2)';r1=f'(5*(2.93-0.01672*{a}))';r2='(-0.00836*25)'
  exact=f'{OUTLET_PRESSURE:.17g}+{FLOW["resistance"]*5/EPS:.17g}*{r0}*(3-y)+9.81*({r0}*(3-y)+{r1}*(9-y^2)/2+{r2}*(27-y^3)/3)'
  d['systems'][0]['equation']['observables'].append(dict(name='error',type='l2_error',test_field='p',parameters=dict(expression=exact)))
  write(d,f'pressure-mms-q{order}-n{n}')
  d=case(n,grouped_picard=False);d['systems']=[d['systems'][4]];d['solve']['initialize']=[]
  for f in d['fields']:
   if f['name']=='Tf':f['order']=order
   if f['name']=='Ts':f['order']=order;f['initial_function']='manufactured_solid'
   if f['name']=='p':f['initial_function']='manufactured_pressure'
  # Ts is represented on a higher order fixed field; its FE interpolation is
  # part of this MMS forcing, so choose exact constant Ts to isolate transport.
  for f in d['fields']:
   if f['name']=='Ts':f.pop('initial_function',None);f['initial_value']=583.15
  rho_in=598.24+2.93*290-.00836*290**2
  gradient=FLOW['resistance']*rho_in*5/EPS+9.81*rho_in
  d['coefficients'].append(dict(name='manufactured_pressure',type='AffinePressure',parameters=dict(offset=OUTLET_PRESSURE+3*gradient,x_slope=0.,z_slope=-gradient)))
  fluid=d['systems'][0]
  for k in fluid['equation']['kernels']:
   if k.get('material_map')=='fluid':k['material_state']=state('fluid','current')
  for k in fluid['equation']['boundary_conditions']:
   if k.get('material_map')=='fluid':k['material_state']=state('fluid','current')
  t='(290+10*sin(pi*y/6)^2)';dt='(10*pi/6*sin(pi*y/3))';d2t='(10*pi*pi/18*cos(pi*y/3))'
  B=EPS**2/FLOW['resistance'];H=EXCHANGE['alpha']*EXCHANGE['area_density']
  rho=f'(598.24+2.93*{t}-0.00836*{t}^2)';dr=f'(2.93-0.01672*{t})';cp=f'(20600-126*{t}+0.2539*{t}^2)';dc=f'(-126+0.5078*{t})';k=f'(0.335+0.0034*{t}-8.82e-6*{t}^2)';dk=f'(0.0034-1.764e-5*{t})';G=f'({B:.17g}*(-9.81*{rho}+{gradient:.17g}))'
  source=f'-{EPS:.17g}*({dk}*{dt}^2+{k}*{d2t})+({B:.17g}*(-9.81*{dr})*{cp}*{t}+{G}*({cp}+{t}*{dc}))*{dt}+{H:.17g}*({t}-310)'
  fluid['equation']['kernels'].append(dict(name='manufactured_source',type='source',test_field='Tf',parameters=dict(expression=source)))
  fluid['equation']['observables'].append(dict(name='error',type='l2_error',test_field='Tf',parameters=dict(expression=f'273.15+{t}')))
  fluid['execution']['residual_scale']=1e8
  fluid['execution']['newton_absolute_tolerance']=1e-12
  write(d,f'energy-mms-q{order}-n{n}')
# L2/Q0 precursor row: exact cell-average decay/birth balance for a linear
# manufactured concentration. This checks the appropriate first-order L2 rate.
for n in [4,8,16]:
 d=case(n,grouped_picard=False);d['systems']=[d['systems'][1]];d['solve']['initialize']=[]
 c=d['systems'][0];c['equation']['kernels']=c['equation']['kernels'][:1]
 c['equation']['kernels'].append(dict(name='manufactured_birth',type='source',test_field='C',parameters=dict(expression='0.0785*1e17*(1+x+2*y)')))
 c['equation']['observables'].append(dict(name='error',type='l2_error',test_field='C',parameters=dict(expression='1e17*(1+x+2*y)')))
 write(d,f'precursor-mms-q0-n{n}')
