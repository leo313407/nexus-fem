#!/usr/bin/env python3
import argparse,copy,json,hashlib,os,pathlib,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--examples',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
out=pathlib.Path(a.output);out.mkdir(parents=True,exist_ok=True);out=pathlib.Path(__import__("tempfile").mkdtemp(prefix="run-",dir=out));print("evidence_directory="+str(out),flush=True);examples=pathlib.Path(a.examples);runs=[]
def run(name,c,error=None):
 c=copy.deepcopy(c)
 if a.ranks>1:
  for m in c['meshes']:m['parallel']=True
 case=out/(name+'.yaml');case.write_text(yaml.safe_dump(c,sort_keys=False));dest=out/name
 cmd=[a.binary,str(case),'--device',a.device,'--no-vis','--no-file-vis','--output',str(dest),'--metrics','metrics.json']
 if a.device=='cuda':cmd+=['--pa']
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 result=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120);(out/(name+'.log')).write_text(result.stdout)
 row={'name':name,'command':cmd,'returncode':result.returncode};runs.append(row)
 (out/'summary.json').write_text(json.dumps({'binary_sha256':hashlib.sha256(pathlib.Path(a.binary).read_bytes()).hexdigest(),'runs':runs},indent=2))
 if error:assert result.returncode==1 and error.lower() in result.stdout.lower(),(name,result.stdout)
 else:
  assert result.returncode==0,(name,result.stdout)
  data=json.loads((dest/'metrics.json').read_text());m=data['systems'][c['systems'][0]['name']];row['metrics']=m
  checked=0
  for key in ['error','reference_temperature_error','reference_pressure_error','u_error','p_error']:
   if key in m:assert m[key]<2e-8,(name,key,m[key]);checked+=1
  assert checked>0
  if 'energy' in m:assert abs(m['energy']-2.5)<2e-9,(name,m['energy'])
  if 'tangent_direction_relative_error' in m:assert m['tangent_direction_relative_error']<1e-7
 (out/'summary.json').write_text(json.dumps({'binary_sha256':hashlib.sha256(pathlib.Path(a.binary).read_bytes()).hexdigest(),'runs':runs},indent=2));print(name,'passed',flush=True)
for name in ['boundary','neumann','robin','darcy']:run(name,yaml.safe_load((examples/(name+'.yaml')).read_text()))
c=yaml.safe_load((examples/'neumann.yaml').read_text());c['systems'][0]['equation']['boundary_conditions'][0]['parameters']={'unused':1.};run('reject-unused-boundary-parameter',c,'Unknown')
c=yaml.safe_load((examples/'neumann.yaml').read_text());c['fields'][0]['family']='L2';run('reject-boundary-space',c,'requires scalar H1')
c=yaml.safe_load((examples/'darcy.yaml').read_text());c['systems'][0]['equation']['kernels'][0]['bindings']['temperature']['unit']='Pa';run('reject-material-input-unit',c,'unit')
