#!/usr/bin/env python3
"""Continuous/restart equivalence and public pseudo-steady failure gates."""
import argparse,copy,hashlib,json,pathlib,shutil,subprocess,sys,yaml
from make_inputs import case
from analyze import compare,summarize
p=argparse.ArgumentParser();p.add_argument('--exe',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--timeout',type=float,default=3600,help='Per invocation wall-clock guard; solver/physics limits are unchanged');a=p.parse_args()
out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);records=[]
def run(name,d,expected):
 path=out/(name+'.yaml');path.write_text(yaml.safe_dump(d,sort_keys=False));dest=out/name
 cmd=[sys.executable,str(pathlib.Path(__file__).with_name('run_case.py')),a.exe,str(path),str(dest),'--device',a.device,'--ranks',str(a.ranks),'--timeout',str(a.timeout)]
 identity_path=dest/'identity.json';identity=json.loads(identity_path.read_text()) if identity_path.exists() else {}
 if 'returncode' not in identity or identity['source_sha256']!=hashlib.sha256(path.read_bytes()).hexdigest() or identity['executable_sha256']!=hashlib.sha256(pathlib.Path(a.exe).read_bytes()).hexdigest():
  subprocess.run(cmd,stdout=subprocess.DEVNULL);identity=json.loads(identity_path.read_text())
 records.append(dict(name=name,**identity));(out/'summary.json').write_text(json.dumps(records,indent=2))
 assert (identity['returncode']==0)==expected,(name,identity['returncode'])
 print(name,'exit',identity['returncode'],flush=True);return dest
for newton in [False,True]:
 mode='newton' if newton else 'picard';d=case(6,newton,True)
 full=run(mode+'-continuous',d,True);assert summarize(full/'run')['passed']
 d['time'].update(max_steps=3,checkpoint_interval=1,checkpoint_directory=str(out/(mode+'-checkpoints')))
 seed=run(mode+'-limited',d,False)
 m=json.loads((seed/'run/metrics.json').read_text());assert m['pseudo_steady']['pseudo.converged']==0
 checkpoint=out/(mode+'-checkpoints')/'step-00000003'
 if not checkpoint.exists():
  checkpoint=sorted((out/(mode+'-checkpoints')).glob('step-*'))[-1]
 assert (checkpoint/'COMMITTED').exists()
 d['time'].update(max_steps=1000,checkpoint_interval=0,restart_from=str(checkpoint))
 resumed=run(mode+'-restart',d,True);comparison=compare(full/'run',resumed/'run');assert comparison['passed']
 records[-1]['comparison']=comparison
 # Tampering must be caught by the existing whole-payload checksum, before
 # any member enters a potentially collective restore operation.
 bad=out/(mode+'-corrupt');shutil.copytree(checkpoint,bad,dirs_exist_ok=True)
 storage=next(bad.rglob('local_storage.txt'));storage.write_text(storage.read_text()+'corrupted\n')
 d['time']['restart_from']=str(bad);failed=run(mode+'-corrupt-rejected',d,False)
 log=(failed/'run.log').read_text();assert any(s in log.lower() for s in ['payload','checksum','content mismatch']),log[-2000:]
# This dimensional model also rejects tiny steps that hit subtraction roundoff
# before nonlinear convergence. The separate public local_storage fixture
# proves the stronger case: accepted tiny update with a large R_st is rejected.
d=case(6,True,True);d['time'].update(dt=1e-5,max_steps=1);d['time']['pseudo_steady'].update(min_dt=1e-9,update_tolerance=.1)
small=run('small-step-not-steady',d,False);m=json.loads((small/'run/metrics.json').read_text())
assert m['pseudo_steady'].get('pseudo.converged',0)==0
if m['time']['accepted_steps']:
 assert m['pseudo_steady']['pseudo.steady_residual']>d['time']['pseudo_steady']['residual_tolerance']
else:
 assert m['time']['attempted_steps']>0 and m['pseudo_steady']['pseudo.rejected_steps']>0
(out/'summary.json').write_text(json.dumps(records,indent=2));print('Restart, tamper rejection and genuine steady-stop gates passed',flush=True)
