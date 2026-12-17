#!/usr/bin/env python3
"""Same-input four-route process wall clocks; profiles are a separate series."""
import argparse,json,os,pathlib,re,statistics,subprocess,sys,yaml
from make_inputs import case
from analyze import summarize
p=argparse.ArgumentParser();p.add_argument('--exe',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--grid',type=int,default=10);p.add_argument('--repeats',type=int,default=3);p.add_argument('--profile',action='store_true');p.add_argument('--timeout',type=float,default=3600,help='Per invocation wall-clock guard, including synchronized profiling overhead');a=p.parse_args()
out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);rows=[]
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
if a.profile:env['NEXUS_PROFILE']='1'
else:env.pop('NEXUS_PROFILE',None)
modes=[('steady-picard',False,False),('steady-newton',True,False),('pseudo-steady-picard',False,True),('pseudo-steady-newton',True,True)]
cards={}
for name,newton,pseudo in modes:
 d=case(a.grid,newton,pseudo);card=out/(name+'.yaml');card.write_text(yaml.safe_dump(d,sort_keys=False));cards[name]=card
for repeat in range(a.repeats):
 for name,_,_ in (modes if repeat%2==0 else list(reversed(modes))):
  dest=out/f'{repeat+1}-{name}'
  cmd=[sys.executable,str(pathlib.Path(__file__).with_name('run_case.py')),a.exe,str(cards[name]),str(dest),'--device',a.device,'--timeout',str(a.timeout)]
  subprocess.run(cmd,env=env,stdout=subprocess.DEVNULL,check=True)
  row=json.loads((dest/'identity.json').read_text());row.update(mode=name,repeat=repeat+1,profile=a.profile,watchdog_seconds=a.timeout)
  result=summarize(dest/'run');assert result['passed'],name
  metrics=json.loads((dest/'run/metrics.json').read_text())
  row['result']=result;row['performance']=metrics['performance'];row['observations']=sum(s.get('plan_calls_observation',0) for s in metrics['systems'].values())
  row['output_observations']=sum(s.get('plan_calls_output_observation',0) for s in metrics['systems'].values())
  row['coupling_sweeps']=len(re.findall(r'^(?:steady|Transient) Picard block .* iteration [1-9]\d*:',(dest/'run.log').read_text(),re.M))
  row['inner_newton_iterations']=sum(sum(k.startswith('newton_inner.') and k.endswith('.linear_iterations') for k in s) for s in metrics['systems'].values())
  row['reported_setup_and_solve_seconds']=metrics['total_seconds']
  row['accepted_steps']=metrics['time']['accepted_steps'];row['attempted_steps']=metrics['time']['attempted_steps']
  row['rejected_steps']=metrics.get('pseudo_steady',{}).get('pseudo.rejected_steps',0)
  row['linear_iterations']=sum(s['linear_iterations'] for s in metrics['systems'].values())
  # Raw per-rank data are written after the output scope closes. The metrics
  # written inside that scope cannot yet contain its full elapsed time.
  if a.profile:row['profile_rank0']=json.loads((dest/'run/performance-rank-00000000.json').read_text())
  rows.append(row)
  (out/'samples.json').write_text(json.dumps(rows,indent=2));print(repeat+1,name,row['wall_seconds'],flush=True)
summary={}
for name,_,_ in modes:
 samples=[r['wall_seconds'] for r in rows if r['mode']==name]
 summary[name]=dict(samples_seconds=samples,median_seconds=statistics.median(samples),mean_seconds=statistics.mean(samples),minimum_seconds=min(samples),maximum_seconds=max(samples))
(out/'summary.json').write_text(json.dumps(dict(grid=a.grid,device=a.device,profile=a.profile,repeats=a.repeats,statistics=summary),indent=2))
print('Complete process wall-clock series recorded; profile runs must not be compared as unprofiled timings.',flush=True)
