#!/usr/bin/env python3
"""Independent polynomial extrema, including complete product-storage derivatives."""
import argparse,json,pathlib,yaml,numpy as np
from numpy.polynomial import Polynomial as P
p=argparse.ArgumentParser();p.add_argument('case');p.add_argument('--output',required=True);a=p.parse_args();d=yaml.safe_load(open(a.case));m={x['name']:x for x in d['materials']};rows=[]
def coefficients(phase,key):
 par=m[phase]['properties'][key]['parameters'];v=lambda n:par[n]['value'];return P([v('c0'),v('c1'),v('c2')]),[v('minimum')-v('offset'),v('maximum')-v('offset')]
def record(name,p,span):
 points=[*span,*[float(x.real) for x in p.deriv().roots() if abs(x.imag)<1e-10 and span[0]<=x.real<=span[1]]];values=[float(p(x)) for x in points];lo=min(values);assert lo>0,(name,points,values)
 rows.append(dict(name=name,interval=span,critical_points=points,critical_values=values,minimum=lo,dense_minimum=float(min(p(np.linspace(*span,10001))))))
for phase in ['solid','fluid']:
 for key in ['pwr_heat_capacity','pwr_conductivity']:
  q,span=coefficients(phase,key);record(phase+'.'+key,q,span)
r,span=coefficients('fluid','pwr_density');record('fluid.density',r,span)
eps=next(k['parameters']['porosity'] for s in d['systems'] for k in s['equation']['kernels'] if k['type']=='EnergyFlux')
c,span=coefficients('fluid','pwr_heat_capacity');record('Uf derivative',(eps*r*c*P([0,1])).deriv(),span)
c,span=coefficients('solid','pwr_heat_capacity');record('Us derivative',((1-eps)*10960*c*P([0,1])).deriv(),span)
for key,prop in m['nuclear']['properties'].items():
 par={k:v['value'] for k,v in prop['parameters'].items()};v=[par['c0']+par['solid_slope']*(s-par['offset'])+par['fluid_slope']*(f-par['offset']) for s in [par['solid_minimum'],par['solid_maximum']] for f in [par['fluid_minimum'],par['fluid_maximum']]];assert min(v)>0;rows.append(dict(name=key,corner_values=v,minimum=min(v)))
pathlib.Path(a.output).write_text(json.dumps(dict(case=a.case,checks=rows),indent=2));print('Exact polynomial extrema and dense interior sampling passed')
