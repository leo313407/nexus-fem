#!/usr/bin/env python3
"""External declaration schema and binding qualification; no built-in physics."""
import argparse,copy,json,pathlib,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--case',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
out=pathlib.Path(a.output);out.mkdir(parents=True,exist_ok=True);original=yaml.safe_load(pathlib.Path(a.case).read_text());results=[]
for name,change,error in [
 ('positive',lambda d:None,None),
 ('missing',lambda d:d['systems'][0]['parameters'].pop('reaction_strength'),'Required component parameter'),
 ('wrong_type',lambda d:d['systems'][0]['parameters'].update(reaction_strength='wrong'),'wrong type'),
 ('quoted_numeric',lambda d:d['systems'][0]['parameters'].update(reaction_strength='1.0'),'wrong type'),
 ('unknown',lambda d:d['systems'][0]['parameters'].update(typo=1),'Unknown component parameter'),
 ('unknown_field',lambda d:d['systems'][0]['parameters'].update(reference_field='absent'),'unknown field'),
 ('platform_in_physics',lambda d:d['systems'][0]['parameters'].update(check_tangent=True),'reserved execution name')]:
 d=copy.deepcopy(original);change(d)
 if a.ranks>1:
  for mesh in d['meshes']:mesh['parallel']=True
 case=out/(name+'.yaml');case.write_text(yaml.safe_dump(d));dest=out/name
 cmd=[a.binary,str(case.resolve()),'--device',a.device,'--output',str(dest.resolve()),'--no-vis','--no-file-vis']
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT);(out/(name+'.log')).write_text(r.stdout)
 if error:assert r.returncode!=0 and error in r.stdout,(name,r.stdout)
 else:
  assert r.returncode==0,r.stdout
  m=json.loads((dest/'metrics.json').read_text())['systems']['chemistry'];assert m['tangent_direction_relative_error']<1e-7
 results.append({'name':name,'returncode':r.returncode})
cmd=[a.binary,str((out/'positive.yaml').resolve()),'--inspect','--device',a.device]
if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120)
(out/'inspect.log').write_text(r.stdout);assert r.returncode==0 and 'Cubic reaction multiplier' in r.stdout and 'reference_field' in r.stdout
(out/'summary.json').write_text(json.dumps(results,indent=2));print('external equation contract passed')
