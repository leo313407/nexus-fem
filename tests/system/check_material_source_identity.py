from case_tools import term
#!/usr/bin/env python3
"""Match actual Accepted material sources to constant-law controls and saved identity."""
from pathlib import Path
import argparse,copy,hashlib,json,pathlib,subprocess
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
r=Path(__file__).resolve().parents[2];out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);out=pathlib.Path(__import__("tempfile").mkdtemp(prefix="run-",dir=out));print("evidence_directory="+str(out),flush=True)
base=json.loads((r/'tests/system/cases/material-energy.json').read_text());base['meshes'][0]['file']=str(r/'examples/materials/two-layer.mesh')
base['material_maps'][0]['assignments']=[{'material':'fuel','attributes':[1,2]}]
base['systems'][0].update(source_unit='W/m3',execution={'bdf_order':2})
term(base['systems'][0],'source').setdefault('parameters',{})['source_value']=100.
base['systems'][0]['equation']['boundary_conditions']=[{'type':'dirichlet','attributes':[1],'value':400.,'unit':'K'},{'type':'dirichlet','attributes':[2],'value':300.,'unit':'K'}]
for i,b in enumerate(base['systems'][0]['equation']['boundary_conditions']):b.update(name='boundary_'+str(i),field='temperature')
base['time'].update(final=.02,dt=.01,max_steps=2)
records=[];comparisons=[]
def save(): (out/'summary.json').write_text(json.dumps({'binary_sha256':hashlib.sha256(Path(a.binary).read_bytes()).hexdigest(),'runs':records,'comparisons':comparisons},indent=2))
def run(c,name):
 folder=out/name;folder.mkdir();case=folder/'case.json';case.write_text(json.dumps(c));dest=folder/'solution'
 cmd=[a.binary,str(case),'--device',a.device,'--no-vis','--output',str(dest),'--metrics','metrics.json']
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 proc=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120);(folder/'stdout.log').write_text(proc.stdout)
 records.append({'name':name,'command':cmd,'returncode':proc.returncode});save();assert proc.returncode==0,(name,proc.stdout)
 values=[]
 for f in sorted(dest.glob('temperature.rank*.gf')):values.extend(float(x) for x in f.read_text().split('Ordering: 0',1)[1].split())
 assert values
 return values
for kind,t in [('uniform',350.),('external',450.)]:
 c=copy.deepcopy(base);c['fields'].append({'name':'environment','mesh':'core','family':'H1','order':1,'initial_value':450.,'quantity':'temperature','unit':'K'})
 binding={'unit':'K','time_level':'accepted'}
 binding.update({'value':t} if kind=='uniform' else {'field':'environment'})
 c['systems'][0]['material_state']['temperature']=binding
 c['materials'][0]['properties']['thermal_conductivity']={'provider':'material_library.linear_temperature','unit':'W/(m K)','execution':'device_native','parameters':{k:{'value':v,'unit':u} for k,v,u in [('reference_value',3.,'W/(m K)'),('reference_temperature',300.,'K'),('temperature_coefficient',.001,'1/K'),('temperature_min',250.,'K'),('temperature_max',1000.,'K')]}}
 cp=out/(kind+'-checkpoint');c['time'].update(checkpoint_interval=1,checkpoint_directory=str(cp))
 actual=run(c,kind)
 generation=(cp/'latest').read_text().strip();expected='uniform:350' if kind=='uniform' else 'environment'
 for rank in range(a.ranks):
  meta=(cp/generation/'systems/heat'/('rank-%08d'%rank)/'system-metadata.txt').read_text()
  assert 'state_source.temperature "'+expected+'"' in meta,meta
  assert 'state_time_level.temperature "accepted"' in meta,meta
  assert 'state_unit.temperature "K"' in meta,meta
 control=copy.deepcopy(c);control['time'].pop('checkpoint_interval');control['time'].pop('checkpoint_directory')
 control['materials'][0]['properties']['thermal_conductivity']={'provider':'material_library.constant','unit':'W/(m K)','value':3.*(1.+.001*(t-300.)),'execution':'device_native'}
 reference=run(control,kind+'-constant-control');err=max(abs(x-y) for x,y in zip(actual,reference));assert err<1e-9,(kind,err)
 comparisons.append({'source':kind,'actual_source_value':t,'temperature_initial_value':350.,'constant_conductivity':3.*(1.+.001*(t-300.)),'field_max_error':err,'tolerance':1e-9,'metadata_source':expected});save()
print('Actual source and checkpoint metadata controls passed',len(comparisons))
