#!/usr/bin/env python3
"""Current/frozen two-group physics and independent author example."""
import argparse,copy,hashlib,json,math,pathlib,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--external',action='store_true');p.add_argument('--example');a=p.parse_args()
r=pathlib.Path(__file__).resolve().parents[2];out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);out=pathlib.Path(__import__("tempfile").mkdtemp(prefix="run-",dir=out));print("evidence_directory="+str(out),flush=True);records=[]
base=yaml.safe_load(pathlib.Path(a.example or r/'modules/neutron_example/two-group.yaml').read_text())
if not a.external:
 base['modules']=['neutronics'];base.pop('materials');base.pop('material_maps')
 system=base['systems'][0];system.pop('material_map');system.pop('material_state')
 system['equation']['kernels']=[x for x in system['equation']['kernels'] if x['type']!='Absorption']
 system['equation']['kernels'].append({'name':'absorption','type':'neutronics.two_group.absorption','fields':['fast','thermal'],
  'parameters':{'diffusion':[1,1],'absorption':[2,2],'nu_fission':[0,0],'neutron_speed':[1,1],'downscatter':0.,'temperature_coefficients':[0,0,.01,.01,0,0,0],'reference_temperature':300.},
  'bindings':{'temperature':{'field':'T','unit':'K','time_level':'current'}}})
def binding(c):return c['systems'][0]['material_state']['temperature'] if a.external else c['systems'][0]['equation']['kernels'][-1]['bindings']['temperature']
def run(name,c,expected=None,error=None,assembled=False):
 c=copy.deepcopy(c)
 if assembled:c['meshes'][0]['parallel']=False;c['systems'][0].setdefault('execution', {})['tangent']='assembled'
 case=out/(name+'.yaml');case.write_text(yaml.safe_dump(c,sort_keys=False));dest=out/name
 cmd=[a.binary,str(case),'--device',a.device,'--no-vis','--no-file-vis','--output',str(dest),'--metrics','metrics.json']
 if a.device=='cuda':cmd+=['--pa']
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 proc=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120);(out/(name+'.log')).write_text(proc.stdout)
 row={'name':name,'command':cmd,'returncode':proc.returncode,'expected_error':error}
 records.append(row);(out/'summary.json').write_text(json.dumps({'sha256':hashlib.sha256(pathlib.Path(a.binary).read_bytes()).hexdigest(),'runs':records},indent=2))
 if error:assert proc.returncode!=0 and error.lower() in proc.stdout.lower(),(name,proc.stdout);return
 assert proc.returncode==0,(name,proc.stdout)
 m=json.loads((dest/'metrics.json').read_text())['systems']['balance'];row['metrics']=m
 if 'inventory_flux' in m:
  assert abs(m['inventory_flux']+m['inventory_precursor']-3.)<1e-9,(name,m)
 else:
  assert abs(m['T_mean']-330.)<1e-8
  for field in ['fast','thermal']:assert abs(m[field+'_mean']-expected)<1e-8,(name,m)
 assert m['tangent_direction_relative_error']<1e-7,(name,m)
 (out/'summary.json').write_text(json.dumps({'sha256':hashlib.sha256(pathlib.Path(a.binary).read_bytes()).hexdigest(),'runs':records},indent=2))
run('current',base,math.exp(-.3))
if a.device=='cpu' and a.ranks==1:run('assembled-current',base,math.exp(-.3),assembled=True)
for level in ['snapshot','accepted']:
 c=copy.deepcopy(base);binding(c)['time_level']=level;run(level,c,1.)
for name,change,error in [
 ('unit',lambda c:binding(c).update(unit='C'),'unit'),
 ('quantity',lambda c:c['fields'][0].update(quantity='pressure'),'quantity'),
 ('components',lambda c:c['fields'][0].update(components=2),'component'),
 ('source',lambda c:binding(c).update(source='wrong'),'source'),
 ('history',lambda c:binding(c).update(time_level='history'),'history')]:
 c=copy.deepcopy(base);change(c);run('reject-'+name,c,error=error)
if not a.external:
 c=copy.deepcopy(base);c['systems'][0]['equation']['kernels'][-1]['parameters'].pop('diffusion');run('reject-missing-data',c,error='Required component parameter is missing')
 c=copy.deepcopy(base);c['fields'][1].pop('unit');run('reject-flux-metadata',c,error='unit')
if not a.external:
 c={'case_version':3,'modules':['neutronics'],'meshes':[{'name':'mesh','nx':4,'ny':4,'parallel':True}],
  'fields':[{'name':'phi','mesh':'mesh','family':'H1','order':1,'quantity':'neutron_flux','unit':'1/(m2 s)','initial_value':1.},
            {'name':'C','mesh':'mesh','family':'L2','order':0,'quantity':'neutron_precursor_density','unit':'1/m3','initial_value':2.}],
  'systems':[{'name': 'balance', 'type': 'transient_composed', 'solver': {'type': 'gmres', 'preconditioner': 'block_diagonal', 'relative_tolerance': 1e-12, 'max_iterations': 100}, 'equation': {'fields': ['phi', 'C'], 'kernels': [{'name': 'flux_storage', 'type': 'mass', 'test_field': 'phi', 'trial_field': 'phi', 'time_derivative': True}, {'name': 'net_prompt_loss', 'type': 'mass', 'test_field': 'phi', 'trial_field': 'phi', 'coefficient': 0.1}, {'name': 'storage', 'type': 'neutronics.precursor.storage', 'test_field': 'C', 'trial_field': 'C'}, {'name': 'decay', 'type': 'neutronics.precursor.decay', 'test_field': 'C', 'trial_field': 'C', 'parameters': {'lambda': 0.2}}, {'name': 'birth', 'type': 'neutronics.precursor.birth', 'test_field': 'C', 'trial_field': 'phi', 'parameters': {'beta': 0.1, 'values': [1.0]}}, {'name': 'emission', 'type': 'neutronics.precursor.emission', 'test_field': 'phi', 'trial_field': 'C', 'parameters': {'lambda': 0.2}}], 'observables': [{'name': 'inventory_flux', 'type': 'integral', 'test_field': 'phi'}, {'name': 'inventory_precursor', 'type': 'integral', 'test_field': 'C'}]}, 'execution': {'check_tangent': True, 'bdf_order': 2}}],
   'time':{'initial':0.,'final':.5,'dt':.1,'max_steps':5},'visualization':{'enabled':False}}
 run('precursor-conservation',c)
 for name,index,patch,error in [('lambda',3,{'lambda':0.},'positive'),('beta',4,{'beta':1.2},'[0,1]'),('cross-section',4,{'values':[-1.]},'nonnegative')]:
  bad=copy.deepcopy(c);bad['systems'][0]['equation']['kernels'][index]['parameters'].update(patch);run('reject-precursor-'+name,bad,error=error)

if not a.external:
 for key,value in [('temperature_coefficients',[.01,.01]),('reference_temperature',300.),('downscatter',.02)]:
  bad=copy.deepcopy(base);item=bad['systems'][0]['equation']['kernels'][-1]
  item.update(type='neutronics.removal',parameters={'groups':2,'diffusion':[1.,1.],'absorption':[2.,2.],'nu_fission':[0.,0.],'chi':[1.,0.],'neutron_speed':[1.,1.],key:value})
  item.pop('bindings',None)
  run('reject-static-multigroup-'+key,bad,error='Unknown component parameter')
print('Neutron Current/Snapshot/Accepted, conservation and strict parameter checks passed',len(records))
