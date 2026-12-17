#!/usr/bin/env python3
"""Independent SDK math/state tests; tutorial classes contain no test fixtures."""
import argparse,copy,hashlib,json,os,pathlib,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--examples',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--fixtures',action='store_true');a=p.parse_args()
out=pathlib.Path(a.output);out.mkdir(parents=True,exist_ok=True);out=pathlib.Path(__import__("tempfile").mkdtemp(prefix="run-",dir=out));print("evidence_directory="+str(out),flush=True)
root=pathlib.Path(a.examples);base=yaml.safe_load((root/'conduction.yaml').read_text());records=[]
def run(name,c,error=None,env=None):
 c=copy.deepcopy(c)
 if a.ranks>1:
  for m in c['meshes']:m['parallel']=True
 case=out/(name+'.yaml');case.write_text(yaml.safe_dump(c,sort_keys=False));dest=out/name
 cmd=[a.binary,str(case),'--device',a.device,'--no-vis','--no-file-vis','--output',str(dest),'--metrics','metrics.json']
 if a.device=='cuda':cmd+=['--pa']
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 process=subprocess.run(cmd,env=os.environ|(env or {}),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=180)
 (out/(name+'.log')).write_text(process.stdout)
 row={'name':name,'command':cmd,'returncode':process.returncode,'environment':env or {}}
 if error:
  assert process.returncode==1 and error.lower() in process.stdout.lower() and 'MPI_Abort' not in process.stdout,(name,process.stdout)
 else:
  assert process.returncode==0,(name,process.stdout)
  data=json.loads((dest/'metrics.json').read_text());s=data['systems'][c['systems'][0]['name']]
  for key in ('error','reference_temperature_error','reference_pressure_error'):
   if key in s:assert s[key]<2e-8,(name,key,s[key])
  assert s['tangent_direction_relative_error']<1e-7,(name,s['tangent_direction_relative_error'])
  row['metrics']=s
 records.append(row);(out/'summary.json').write_text(json.dumps({'binary_sha256':hashlib.sha256(pathlib.Path(a.binary).read_bytes()).hexdigest(),'runs':records},indent=2))
 print(name,'passed',flush=True)
 return row
run('reaction',yaml.safe_load((root/'reaction.yaml').read_text()))
run('material-kernel',yaml.safe_load((root/'material-kernel.yaml').read_text()))
current=run('current',base);assert current['metrics']['plan_calls_compiled_scalar_product']==1
scaled=copy.deepcopy(base);scaled['systems'][0]['equation']['kernels'][0]['scale']=1.7;scaled['systems'][0]['equation']['kernels'][1]['coefficient']=-.44*1.7
run('scaled',scaled);run('scaled-generic',scaled,env={'NEXUS_DISABLE_SCALAR_PRODUCT_COMPILATION':'1'})
plain=run('generic-control',base,env={'NEXUS_DISABLE_SCALAR_PRODUCT_COMPILATION':'1'});assert plain['metrics'].get('plan_calls_compiled_scalar_product',0)==0
for mode in ('snapshot','accepted','uniform'):
 c=copy.deepcopy(base);states=c['systems'][0]['material_state']
 if mode=='uniform':states['pressure']={'value':2.8,'unit':'Pa'}
 else:states['pressure'].update(time_level=mode,refresh='accepted' if mode=='accepted' else 'subsolve')
 c['systems'][0]['equation']['kernels'][1]['coefficient']=-.432
 run(mode+'-pressure',c)
for mode in ('snapshot','accepted'):
 c=copy.deepcopy(base)
 for b in c['systems'][0]['material_state'].values():b.update(time_level=mode,refresh='accepted' if mode=='accepted' else 'subsolve')
 c['systems'][0]['equation']['kernels'][1]['coefficient']=0
 run(mode+'-all',c)
if a.device=='cpu' and a.ranks==1:
 c=copy.deepcopy(base);c['systems'][0].setdefault('execution', {})['tangent']='assembled';run('assembled',c)
for name,change,message in [
 ('input-unit',lambda c:c['systems'][0]['material_state']['pressure'].update(unit='K'),'unit/component mismatch'),
 ('parameter-unit',lambda c:c['materials'][0]['properties']['thermal_conductivity']['parameters'].update(k0={'value':2,'unit':'K'}),'parameter unit mismatch'),
 ('unknown-parameter',lambda c:c['materials'][0]['properties']['thermal_conductivity']['parameters'].update(typo={'value':1,'unit':'1'}),'unknown material parameter'),
 ('missing-input',lambda c:c['systems'][0]['material_state'].pop('pressure'),'Missing material input'),
 ('history',lambda c:c['systems'][0]['material_state']['pressure'].update(time_level='history'),'unsupported scalar material state level'),
 ('component',lambda c:c['systems'][0]['material_state']['pressure'].update(component=1),'unit/component mismatch'),
 ('quantity',lambda c:c['fields'][1].update(quantity='temperature'),'physical quantity mismatch'),
 ('space',lambda c:c['fields'][1].update(family='RT'),'space/component mismatch'),
 ('physical-domain',lambda c:c['materials'][0]['properties']['thermal_conductivity']['parameters'].update(k0={'value':-1,'unit':'W/(m K)'}),'must be positive')]:
 c=copy.deepcopy(base);change(c);run(name,c,message)
if a.fixtures:
 c=copy.deepcopy(base);c['materials'][0]['properties']['thermal_conductivity']['provider']='ValueOnlyConductivity'
 run('missing-derivative',c,'requires analytic derivative')
 for b in c['systems'][0]['material_state'].values():b.update(time_level='snapshot',refresh='subsolve')
 c['systems'][0]['equation']['kernels'][1]['coefficient']=0
 run('explicit-value-only-freeze',c)
print('authoring qualification passed',len(records),flush=True)
