#!/usr/bin/env python3
"""Each selection must run with only its actual material dependencies present."""
import argparse,copy,json,os,pathlib,subprocess,yaml,hashlib
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--output',required=True)
p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
out=pathlib.Path(a.output);out.mkdir(parents=True,exist_ok=True);out=pathlib.Path(__import__("tempfile").mkdtemp(prefix="run-",dir=out));print("evidence_directory="+str(out),flush=True);records=[]
base={'case_version':3,'modules':['thermal'],'meshes':[{'name':'mesh','nx':4,'ny':4,'parallel':True}],
 'fields':[{'name':'T','mesh':'mesh','family':'H1','order':1,'quantity':'temperature','unit':'K','initial_value':4.}],
 'materials':[{'id':'test','name':'test','model':'analytic','phase':'solid','properties':{}}],
 'material_maps':[{'name':'props','mesh':'mesh','assignments':[{'material':'test','attributes':[1]}]}],
 'systems':[{'name':'heat','type':'transient_composed','material_map':'props','solver':{'type':'cg','relative_tolerance':1e-12,'max_iterations':100},
 'equation':{'fields':['T'],'kernels':[],'observables':[{'name':'mean','type':'mean','test_field':'T'}]}}],
 'time':{'initial':0.,'final':.2,'dt':.1,'max_steps':2},'visualization':{'enabled':False}}
def constant(unit,value):return {'provider':'material_library.constant','unit':unit,'parameters':{'value':{'value':value,'unit':unit}}}
def role(name,parameters=None):return {'name':name,'type':'thermal.energy.'+name,'test_field':'T','parameters':parameters or {},'bindings':{'temperature':{'field':'T','unit':'K','time_level':'current'}}}
def run(name,c,expected=None):
 c=copy.deepcopy(c);case=out/(name+'.yaml');case.write_text(yaml.safe_dump(c,sort_keys=False));dest=out/name
 cmd=[str(pathlib.Path(a.binary).resolve()),str(case),'--device',a.device,'--no-vis','--no-file-vis','--output',str(dest),'--metrics','metrics.json']
 if a.device=='cuda':cmd+=['--pa']
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 result=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120);(out/(name+'.log')).write_text(result.stdout)
 row={'name':name,'command':cmd,'returncode':result.returncode}
 if expected:assert result.returncode!=0 and expected.lower() in result.stdout.lower(),(name,result.stdout)
 else:
  assert result.returncode==0,(name,result.stdout)
  metrics=json.loads((dest/'metrics.json').read_text());row['metrics']=metrics['systems']['heat'];assert abs(row['metrics']['mean']-4)<1e-9,row
 records.append(row);(out/'summary.json').write_text(json.dumps({'program_sha256':hashlib.sha256(pathlib.Path(a.binary).read_bytes()).hexdigest(),'runs':records},indent=2));print(name,'passed',flush=True)
c=copy.deepcopy(base);c['materials'][0]['properties']={'mass_density':constant('kg/m3',2.),'specific_heat_capacity':constant('J/(kg K)',3.)}
c['systems'][0]['equation']['kernels']=[role('storage',{})]
run('storage_without_conductivity_or_source',c)
del c['materials'][0]['properties']['specific_heat_capacity'];run('storage_missing_selected_capacity',c,'missing required property specific_heat_capacity')
c=copy.deepcopy(base);c['materials'][0]['properties']={'thermal_conductivity':constant('W/(m K)',2.)}
c['systems'][0]['equation']['kernels']=[role('diffusion',{})]
c['systems'][0]['equation']['boundary_conditions']=[{'name':'fixed','type':'dirichlet','field':'T','value':4.,'unit':'K','attributes':[1,2,3,4]}]
run('diffusion_without_density_or_capacity',c)
steady=copy.deepcopy(c);steady['systems'][0]['type']='composed';steady.pop('time');run('reject_uninitialized_steady_lifecycle',steady,'requires a transient equation')
del c['materials'][0]['properties']['thermal_conductivity'];run('diffusion_missing_selected_conductivity',c,'missing required property thermal_conductivity')

c=copy.deepcopy(base);c['materials'][0]['properties']={'mass_density':constant('kg/m3',2.),'specific_heat_capacity':constant('J/(kg K)',3.)}
c['systems'][0]['equation']['kernels']=[role('storage',{'source_coefficient':'unused'})]
run('reject_unused_strict_parameter',c,'Unknown')
c['systems'][0]['equation']['kernels']=[role('storage'),role('initial',{'initial_expression':'4'})]
c['coefficients']=[{'name':'initial','type':'LinearTemperature','parameters':{'offset':4.,'slope':0.,'rate':0.}}];c['fields'][0]['initial_function']='initial';c['fields'][0].pop('initial_value')
run('reject_retired_initial_term',c,'Unknown contribution')
c=copy.deepcopy(base);c.pop('materials');c.pop('material_maps');c['systems'][0].pop('material_map')
c['systems'][0]['equation']['kernels']=[role('storage'),role('diffusion',{'diffusivity':1.}),dict(role('diffusion',{'diffusivity':2.}),name='another_diffusion')]
run('reject_conflicting_shared_resource',c,'Conflicting shared resource parameter')


c=copy.deepcopy(base);c.pop('materials');c.pop('material_maps');c['systems'][0].pop('material_map')
c['systems'][0]['equation']['kernels']=[role('storage'),role('advection',{'capacity_coefficient':'ignored'})]
run('reject_unused_advection_capacity',c,'Unknown')
c['coefficients']=[{'name':'capacity','type':'value','value':2.}]
c['systems'][0]['equation']['kernels']=[role('storage',{'capacity_coefficient':'capacity'})]
c['systems'][0]['equation']['observables'].append(role('integral'))
run('capacity_weighted_energy',c)
assert abs(records[-1]['metrics']['integral']-8.)<1e-10,records[-1]
print('selected-resource qualification passed',len(records))
