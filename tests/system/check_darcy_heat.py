#!/usr/bin/env python3
"""Manufactured RT/L2/H1 problem: both cross derivatives, partitioned and
monolithic convergence, conservation, and pressure refinement."""
import argparse,copy,json,math,pathlib,re,subprocess
from case_tools import load_case
p=argparse.ArgumentParser()
for key in ('nexus','output'):p.add_argument('--'+key,required=True)
p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--mpiexec',default='mpiexec')
p.add_argument('--preconditioner',choices=['auto','local_ilu','mass_schur_amg'],default='auto');a=p.parse_args()
root=pathlib.Path(a.output).resolve();root.mkdir(parents=True,exist_ok=True)
solver=dict(type='fgmres',preconditioner='auto',relative_tolerance=1e-11,absolute_tolerance=1e-13,max_iterations=5000,krylov_dimension=200)
if a.preconditioner=='local_ilu':solver.update(preconditioner='local_ilu',local_ilu=dict(fill_level=0,reordering='none',triangular_solve='direct'))
if a.preconditioner=='mass_schur_amg':solver.update(preconditioner='mass_schur_amg')
base=load_case(pathlib.Path(__file__).resolve().parents[2]/'examples/porous_flow/darcy-heat-mms.yaml')
base['runtime']={'device':a.device,'device_policy':'round_robin_shared'}
base['meshes'][0].update(nx=8,ny=8,parallel=a.ranks>1 or a.preconditioner!='auto')
for system in base['systems']:
 system['solver']=copy.deepcopy(solver)
 system.setdefault('execution',{})['check_tangent']=True
base['coupling']={'scheme':'picard','relative_tolerance':1e-9,'max_iterations':60,'relaxation_method':'anderson'}

report={}
def run(c,tag):
 path=root/(tag+'.json');path.write_text(json.dumps(c,indent=2));out=root/tag
 cmd=[a.nexus,str(path),'--device',a.device,'--output',str(out),'--metrics','metrics.json']
 if a.ranks>1:
  if a.device=='cuda':cmd+=['--device-policy','round_robin_shared']
  cmd=[a.mpiexec,'-n',str(a.ranks)]+cmd
 r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=300);(root/(tag+'.log')).write_text(r.stdout)
 assert r.returncode==0,(tag,r.stdout[-4000:])
 m=json.loads((out/'metrics.json').read_text());s={k:v for sys in m['systems'].values() for k,v in sys.items()}
 for prefix in ['flow.','energy.']:
  for key,value in list(s.items()):
   if key.startswith(prefix):s[key[len(prefix):]]=value
 for sys in m['systems'].values():
  assert sys['platform_equation_plan']==1
  assert sys['tangent_direction_relative_error']<1e-7
  assert sys['block_residual_norm']<1e-7
 assert s['temperature_reference_l2_error']<1e-5
 assert s['velocity_reference_l2_error']<1e-3
 assert s['pressure_reference_l2_error']<.02
 assert s['velocity_divergence_l2']<1e-7
 assert abs(s['temperature_min']-1)<1e-9 and abs(s['temperature_max']-3)<1e-9
 if 'coupled' in m['systems']:
  assert s['tangent_cross_relative_error']<1e-7 and s['tangent_cross_minimum_norm']>1e-8
 report[tag]=m;return s
mono=run(copy.deepcopy(base),'monolithic')
partition=copy.deepcopy(base);partition['solve'].pop('groups')
for sys in partition['systems']:
 for k in sys['equation']['kernels']:
  for section in ('bindings','material_state'):
   for b in k.get(section,{}).values():
    if b.get('field') and b['field'] not in sys['equation']['fields']:b['time_level']='snapshot'
part=run(partition,'partitioned')
for key in ('pressure_reference_l2_error','velocity_reference_l2_error'):
 assert abs(part[key]-mono[key])<1e-7,(key,part[key],mono[key])
# A genuinely linear Picard subsolve freezes both cross-member coefficients
# and k(T), while retaining the Current gradient. Monitor all constrained
# members together; the diagnostic must not alter the first actual scan.
if a.ranks==1:
 linear=copy.deepcopy(partition)
 for sys in linear['systems']:sys['execution']['solve_mode']='linear'
 linear['systems'][1]['equation']['kernels'][0]['material_state']['temperature'].update(time_level='snapshot',refresh='per_iteration')
 linear['coupling'].update(relaxation=1.,relaxation_method='fixed_sweep',monitor_residual=True)
 monitor_newton=copy.deepcopy(base)
 monitor_newton['solve']['groups'][0]['newton']={'print_level':1}
 run(monitor_newton,'monitor-newton')
 run(linear,'linear-picard')
 accelerated=copy.deepcopy(linear);accelerated['coupling'].update(relaxation_method='anderson',anderson_depth=4)
 run(accelerated,'linear-anderson')
 unmonitored=copy.deepcopy(linear);unmonitored['coupling']['monitor_residual']=False
 run(unmonitored,'linear-unmonitored')
 def field(tag,name):
  files=list((root/tag).glob(name+'*.gf'));assert len(files)==1,files
  return [float(v) for v in files[0].read_text().split('Ordering: 0',1)[1].split()]
 reference=float(re.search(r'iteration 0: scaled_residual=([^,]+)',(root/'monitor-newton.log').read_text())[1])
 for tag in ['linear-picard','linear-anderson']:
  initial=float(re.search(r'iteration 0:.*scaled_residual_l2=([^,]+)',(root/(tag+'.log')).read_text())[1])
  assert abs(initial/reference-1)<1e-12,(tag,initial,reference)
  for sys in report[tag]['systems'].values():
   assert sys['linear_fast_path']==1 and sys['newton_iterations']==sys['newton_residual_evaluations']==0
  for name in ['velocity','pressure','temperature']:
   assert max(abs(x-y) for x,y in zip(field(tag,name),field('monitor-newton',name)))<1e-8
 for name in ['velocity','pressure','temperature']:
  assert max(abs(x-y) for x,y in zip(field('linear-picard',name),field('linear-unmonitored',name)))<1e-12
 first=lambda tag:float(re.search(r'iteration 1: update=([^,]+)',(root/(tag+'.log')).read_text())[1])
 assert abs(first('linear-picard')-first('linear-unmonitored'))<1e-14
fine=copy.deepcopy(base);fine['meshes'][0].update(nx=16,ny=16);refined=run(fine,'h-half')
assert refined['pressure_reference_l2_error']<.3*mono['pressure_reference_l2_error']
(root/'qualification.json').write_text(json.dumps(report,indent=2));print('Darcy heat accepted:',root)
