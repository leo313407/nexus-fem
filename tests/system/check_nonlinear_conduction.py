#!/usr/bin/env python3
"""Production k(T): Newton/Picard/linear agreement, BDF3, restart and rejection."""
import argparse, copy, json, math, pathlib, re, shutil, subprocess
from case_tools import load_case, term
p=argparse.ArgumentParser()
for key in ('nexus','case','device','output'):p.add_argument('--'+key,required=True)
a=p.parse_args();root=pathlib.Path(a.output).resolve();root.mkdir(parents=True,exist_ok=True)
base=load_case(a.case);records=[]
def run(name,case,extra=(),error=None,code=0):
 path=root/(name+'.json');path.write_text(json.dumps(case));dest=root/name
 cmd=[a.nexus,str(path),'--device',a.device,'--no-vis','--no-file-vis','--output',str(dest),'--metrics','metrics.json',*extra]
 r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180)
 (root/(name+'.log')).write_text(r.stdout);records.append({'name':name,'command':cmd,'returncode':r.returncode,'expected_error':error})
 (root/'report.json').write_text(json.dumps(records,indent=2))
 assert r.returncode==code,(name,r.returncode,r.stdout)
 if error:assert error in r.stdout,(name,r.stdout)
 if code==1:return
 m=json.loads((dest/'metrics.json').read_text());return m,m['systems']['heat']
def check(h,key,bound):assert h[key]<bound,(key,h[key],bound)
base['systems'][0]['execution']['newton_print_level']=1
m,h=run('newton',base)
assert h['assembly']==('full' if a.device=='cpu' else 'partial')
assert h['solver']=='newton_analytic_gmres' and h['newton_iterations']>0
for key,tol in [('newton_scaled_residual',1e-8),('reference_l2_error',1e-8),('tangent_direction_relative_error',1e-7)]:check(h,key,tol)
run('invalid-linear',base,['--execution','heat.solve_mode=linear'],error='solve_mode=linear conflicts',code=1)
# A material self-Snapshot must refresh between Picard sweeps, while retaining
# the current temperature-gradient direction inside each linear subsolve.
picard=copy.deepcopy(base);s=picard['systems'][0]
s['execution']['solve_mode']='linear'
binding=s['equation']['kernels'][0]['material_state']['temperature']
binding.update(time_level='snapshot',refresh='per_iteration')
picard['coupling']=dict(scheme='picard',relaxation=1.,relative_tolerance=1e-10,
                        max_iterations=100,monitor_residual=True)
m,h=run('material-self-picard',picard)
assert m['picard_iterations']>1 and m['dependency_schedule']['blocks'][0]['cyclic']
assert h['linear_fast_path']==1 and h['newton_iterations']==0
check(h,'reference_l2_error',1e-8)
newton_initial=float(re.search(r'iteration 0: scaled_residual=([^,]+)',(root/'newton.log').read_text())[1])
picard_initial=float(re.search(r'iteration 0:.*scaled_residual_l2=([^,]+)',(root/'material-self-picard.log').read_text())[1])
assert abs(picard_initial/newton_initial-1)<1e-12,(picard_initial,newton_initial)
frozen=copy.deepcopy(picard)
frozen['systems'][0]['equation']['kernels'][0]['material_state']['temperature']['refresh']='subsolve'
m,h=run('material-self-frozen',frozen)
assert m['picard_iterations']==0 and h['reference_l2_error']>1e-4
# The diagnostic's temporary boundary projection must not change the actual
# first Picard input or the fixed-point update measured from the YAML initial field.
frozen_values=[float(v) for v in (root/'material-self-frozen/temperature.gf').read_text().split('Ordering: 0',1)[1].split()]
expected_update=math.sqrt(sum((v-1.4)**2 for v in frozen_values)/sum(v*v for v in frozen_values))
first_update=float(re.search(r'iteration 1: update=([^,]+)',(root/'material-self-picard.log').read_text())[1])
assert abs(first_update/expected_update-1)<1e-10,(first_update,expected_update)
for layer in ('current','accepted'):
 invalid=copy.deepcopy(picard)
 invalid['systems'][0]['equation']['kernels'][0]['material_state']['temperature']['time_level']=layer
 run('invalid-material-refresh-'+layer,invalid,error='Material input refresh conflicts with state layer',code=1)
linear=copy.deepcopy(base);linear.pop('materials');linear.pop('material_maps');s=linear['systems'][0];s.pop('material_map');s['execution']['solve_mode']='linear'
for k in s['equation']['kernels']+s['equation']['observables']:
 k.pop('material_map',None);k.pop('material_state',None)
term(s,'source')['coefficient']=0.
m,h=run('linear',linear)
assert h['linear_fast_path']==1 and h['newton_residual_evaluations']==h['newton_iterations']==0
assert h['preconditioner']==('jacobi' if a.device=='cpu' else 'pa_jacobi');check(h,'reference_l2_error',1e-8)
if a.device=='cpu':
 for tangent in ('assembled','difference'):
  m,h=run(tangent,base,['--execution','heat.tangent='+tangent]);check(h,'reference_l2_error',1e-8)
transient=copy.deepcopy(base);transient['solve']['mode']='transient';s=transient['systems'][0];s['type']='transient_composed';s['execution']['bdf_order']=3
s['equation']['kernels'].append({'name':'storage','type':'mass','test_field':'temperature','trial_field':'temperature','time_derivative':True})
transient['time']={'initial':0.,'dt':.05,'final':.3}
cp=root/'checkpoint';shutil.rmtree(cp,ignore_errors=True)
continuous,h=run('continuous',transient);assert h['bdf_order']==3 and h['accepted_material_revision']==6
continuous_norm=h['accepted_conductivity_l2']
seed=copy.deepcopy(transient);seed['time'].update(final=.15,checkpoint_interval=3,checkpoint_directory=str(cp))
m,h=run('seed',seed);assert h['accepted_material_revision']==3;seed_norm=h['accepted_conductivity_l2']
restart=copy.deepcopy(transient);restart['time']['restart_from']=str(cp)
m,h=run('restart',restart);assert h['bdf_order']==3 and h['accepted_material_revision']==6
assert abs(h['accepted_conductivity_l2']-continuous_norm)<1e-10
reject=copy.deepcopy(restart);reject['coupling']={'fault_injection':{'rank':0,'subsystem':'heat','iteration':1}}
m,h=run('reject',reject,error='rejected collectively',code=2)
assert m['time']['accepted_steps']==3 and h['accepted_material_revision']==3
assert abs(h['accepted_conductivity_l2']-seed_norm)<1e-10
def field(name):
 text=(root/name/'temperature.gf').read_text();return [float(x) for x in text.split('Ordering: 0',1)[1].split()]
assert max(abs(x-y) for x,y in zip(field('continuous'),field('restart')))<1e-11
assert (root/'seed/temperature.gf').read_bytes()==(root/'reject/temperature.gf').read_bytes()
print('Nonlinear conduction and complete accepted-state recovery passed')
