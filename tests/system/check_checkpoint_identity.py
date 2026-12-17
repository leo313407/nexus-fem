#!/usr/bin/env python3
"""V6 used-provider identity and every-rank integrity through production thermal."""
import argparse,copy,hashlib,json,os,pathlib,subprocess
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
r=pathlib.Path(__file__).resolve().parents[2];out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);out=pathlib.Path(__import__("tempfile").mkdtemp(prefix="run-",dir=out));print("evidence_directory="+str(out),flush=True);records=[]
base=json.loads((r/'tests/system/cases/material-energy.json').read_text());base['meshes'][0]['file']=str(r/'examples/materials/two-layer.mesh')
for m in base['materials']:m['properties']['thermal_conductivity']={'provider':'identity.used','unit':'W/(m K)','value':3.,'execution':'device_native'}
base['time'].update(final=.01,dt=.01,max_steps=1,checkpoint_interval=1,checkpoint_directory=str(out/'checkpoint'))
def run(name,c,error=None,env=None,binary=None):
 case=out/(name+'.json');case.write_text(json.dumps(c));dest=out/name
 cmd=[binary or a.binary,str(case),'--device',a.device,'--no-vis','--output',str(dest),'--metrics','metrics.json']
 if a.device=='cuda':cmd+=['--pa']
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 proc=subprocess.run(cmd,env=os.environ|(env or {}),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120)
 (out/(name+'.log')).write_text(proc.stdout)
 records.append({'name':name,'command':cmd,'returncode':proc.returncode,'environment':env or {},'expected_error':error})
 (out/'summary.json').write_text(json.dumps({'sha256':hashlib.sha256(pathlib.Path(a.binary).read_bytes()).hexdigest(),'runs':records},indent=2))
 if error:assert proc.returncode!=0 and error.lower() in proc.stdout.lower(),(name,proc.stdout);return
 assert proc.returncode==0,(name,proc.stdout)
 return [float(v) for f in sorted(dest.glob('temperature.rank*.gf')) for v in f.read_text().split('Ordering: 0',1)[1].split()]
run('seed',base)
cp=out/'checkpoint';generation=cp/(cp/'latest').read_text().strip();manifest=generation/'manifest.txt';assert manifest.read_text().startswith('NEXUS_CHECKPOINT_V6')
restart=copy.deepcopy(base);restart['time'].update(final=.02,max_steps=2,checkpoint_interval=0,restart_from=str(cp))
reference=run('restart',restart);unused=run('unused-provider-restart',restart,env={'NEXUS_TEST_UNUSED_PROVIDER':'1'})
assert len(reference)==len(unused) and max(abs(x-y) for x,y in zip(reference,unused))<1e-10
run('reject-used-revision',restart,'metadata mismatch',env={'NEXUS_TEST_USED_REVISION':'changed'})
changed=copy.deepcopy(restart);changed['materials'][0]['properties']['thermal_conductivity']['value']=3.1;run('reject-used-parameter',changed,'case fingerprint mismatch')
rank=generation/'systems/heat'/('rank-%08d'%(a.ranks-1))/'system-metadata.txt';original=rank.read_text();root_original=manifest.read_text()
def remove_property(text):
 lines=text.splitlines();removed=[x for x in lines if ' property.thermal_conductivity@1 ' in x];assert len(removed)==1
 result=[]
 for line in lines:
  if line in removed:continue
  if line.startswith('metadata_count '):parts=line.split();parts[-1]=str(int(parts[-1])-1);line=' '.join(parts)
  result.append(line)
 return '\n'.join(result)+'\n'
rank.write_text(remove_property(original))
if a.ranks==1:manifest.write_text(remove_property(root_original))
run('reject-missing-rank-identity',restart,'lacks system metadata');rank.write_text(original);manifest.write_text(root_original)
rank.write_text(original.replace('property.thermal_conductivity@1 "','property.thermal_conductivity@1 "corrupt-'))
if a.ranks==1:manifest.write_text(root_original.replace('property.thermal_conductivity@1 "','property.thermal_conductivity@1 "corrupt-'))
run('reject-rank-data',restart,'metadata mismatch');rank.write_text(original);manifest.write_text(root_original)
observation=next((generation/'systems/heat'/('rank-%08d'%(a.ranks-1))).rglob('observations.state'))
observation_data=observation.read_bytes();observation.unlink()
run('reject-missing-observation',restart,'Checkpoint payload mismatch')
observation.write_bytes(observation_data)
# Corrupt an existing payload, not just its presence; no rank may start restore.
state_file=next((generation/'systems/heat'/('rank-%08d'%(a.ranks-1))).rglob('state_0.vec'))
state_data=state_file.read_bytes();state_file.write_bytes(state_data+b'corrupt')
run('reject-corrupt-state-vector',restart,'Checkpoint payload mismatch')
state_file.write_bytes(state_data)
run('restore-after-payload-repair',restart)

for version in range(1,6):
 manifest.write_text(root_original.replace('NEXUS_CHECKPOINT_V6','NEXUS_CHECKPOINT_V'+str(version)))
 run('reject-retired-version-'+str(version),restart,'Unsupported checkpoint version')
manifest.write_text(root_original)
print('Checkpoint identity qualification passed',len(records))
