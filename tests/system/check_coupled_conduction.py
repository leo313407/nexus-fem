#!/usr/bin/env python3
"""Cross JVP, explicit partition freezing, lifting and group solver controls."""
import argparse,copy,json,pathlib,subprocess
from case_tools import load_case,term
p=argparse.ArgumentParser()
for name in ('nexus','case','device','output'):p.add_argument('--'+name,required=True)
a=p.parse_args();out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);base=load_case(a.case);records=[]
def run(name,c,error=None):
 case=out/(name+'.json');case.write_text(json.dumps(c));dest=out/name
 command=[a.nexus,str(case),'--device',a.device,'--output',str(dest),'--no-vis','--no-file-vis','--metrics','metrics.json']
 r=subprocess.run(command,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180);(out/(name+'.log')).write_text(r.stdout)
 records.append(dict(name=name,command=command,returncode=r.returncode));(out/'report.json').write_text(json.dumps(records,indent=2))
 if error:assert r.returncode!=0 and error in r.stdout,(name,r.stdout);return
 assert r.returncode==0,(name,r.stdout);return json.loads((dest/'metrics.json').read_text())
def group_check(m):
 s=m['systems']['coupled_heat']
 for member in ('heater','sink'):assert s[member+'.reference_l2_error']<1e-8,s
 return s
m=run('monolithic',base);s=group_check(m)
assert s['assembly']==('full' if a.device=='cpu' else 'partial')
assert m['picard_iterations']==0 and s['newton_iterations']>0
assert s['newton_scaled_residual']<1e-8 and s['tangent_cross_minimum_norm']>.01 and s['tangent_cross_relative_error']<1e-7
part=copy.deepcopy(base);part['solve'].pop('groups')
for system in part['systems']:term(system,'exchange')['trial_state']='snapshot'
for name,anderson in [('partitioned',False),('anderson',True)]:
 c=copy.deepcopy(part)
 if anderson:c['coupling'].update(relaxation_method='anderson',anderson_depth=4)
 m=run(name,c);assert m['picard_iterations']>0 and m['picard_fixed_point_defect']<1e-9,m
 for row in ('heater','sink'):
  s=m['systems'][row];assert s['reference_l2_error']<1e-8 and s['coupled_scaled_residual']<1e-9,s
  def values(tag):return [float(v) for v in (out/tag/(row+'_temperature.gf')).read_text().split('Ordering: 0',1)[1].split()]
  assert max(abs(x-y) for x,y in zip(values('monolithic'),values(name)))<1e-8
linear=copy.deepcopy(base);linear['solve']['groups'][0]['solve_mode']='linear'
run('invalid-linear',linear,error='equation term heater.thermal_conductivity')
for system,source in zip(linear['systems'],[-2.,1.5]):
 for k in system['equation']['kernels']+system['equation']['observables']:
  if 'temperature_coefficient' in k.get('parameters',{}):k['parameters']['temperature_coefficient']=0.;k.pop('material_state',None)
 term(system,'source')['coefficient']=source
m=run('linear',linear);s=group_check(m);assert s['linear_fast_path']==1 and s['newton_residual_evaluations']==0
c=copy.deepcopy(base);c['solve']['groups'][0].update(solver={'type':'fgmres'},newton={'preconditioner_interval':50})
s=group_check(run('group-controls',c));assert s['solver']=='newton_analytic_fgmres' and s['newton_preconditioner_updates']==1
for name,c in [('chebyshev',copy.deepcopy(base)),('chebyshev-linear',copy.deepcopy(linear))]:
 c['solve']['groups'][0]['solver']={'type':'gmres','preconditioner':'chebyshev','chebyshev_order':5}
 s=group_check(run(name,c))
 if name.endswith('linear'):assert s['newton_residual_evaluations']==0
print('Coupled conduction qualification passed')
