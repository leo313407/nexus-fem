#!/usr/bin/env python3
"""Independent complete author application: actual events, conservation, parameters and restart."""
import argparse,copy,csv,hashlib,json,os,pathlib,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--examples',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);out=pathlib.Path(__import__("tempfile").mkdtemp(prefix="run-",dir=out));print("evidence_directory="+str(out),flush=True);binary=pathlib.Path(a.binary).resolve();root=pathlib.Path(a.examples).resolve()
base=yaml.safe_load((root/'exchange.yaml').read_text());records=[]
def run(name,c,expected=None):
    case=out/(name+'.yaml');case.write_text(yaml.safe_dump(c,sort_keys=False));dest=out/name
    command=[str(binary),str(case),'--device',a.device,'--no-vis','--no-file-vis','--output',str(dest),'--metrics','metrics.json']
    if a.device=='cuda':command+=['--pa']
    if a.ranks>1:command=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+command+['--device-policy','round_robin_shared']
    process=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120);(out/(name+'.log')).write_text(process.stdout)
    record={'name':name,'command':command,'returncode':process.returncode,'case_sha256':hashlib.sha256(case.read_bytes()).hexdigest()};records.append(record)
    (out/'summary.json').write_text(json.dumps({'program_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'runs':records},indent=2))
    if expected:
        assert process.returncode and expected.lower() in process.stdout.lower(),(name,process.stdout);return
    assert process.returncode==0,(name,process.stdout)
    data=json.loads((dest/'metrics.json').read_text());record['metrics']=data['systems']['exchange'];return record['metrics'],dest
m,folder=run('complete',base)
assert m['bdf_order_max']==1 and m['tangent_direction_relative_error']<1e-7,m
for field,sign in [('Ts',1),('Tf',-1)]:
    expected=2+sign*1.02**-10
    assert abs(m[field+'_total']-expected)<2e-9,(field,m)
    assert m[field+'_error']<2e-9,(field,m)
    assert m['observations.'+field+'_error.evaluations']==11,m
    assert m['observations.'+field+'_total.evaluations']==11,m
    assert m['observations.'+field+'_before.evaluations']==6,m
assert abs(m['Ts_total']+m['Tf_total']-4.)<2e-9,m
rows=list(csv.DictReader((folder/'exchange.csv').open()));assert len(rows)==11,rows
for row in rows:assert abs(float(row['solid'])+float(row['fluid'])-4.)<2e-9,row
changed=copy.deepcopy(base)
for term in changed['systems'][0]['equation']['kernels']:
    if term['type']=='Exchange':term['parameters']={'coefficient':2.}
for obs in changed['systems'][0]['equation']['observables']:
    if obs['type']=='l2_error':obs['parameters']['expression']=obs['parameters']['expression'].replace('1.02','1.04')
changed_metrics,_=run('parameter-actual-effect',changed)
assert abs(changed_metrics['Ts_total']-(2+1.04**-10))<2e-9
assert abs(changed_metrics['Ts_total']-m['Ts_total'])>.1
seed=copy.deepcopy(base);seed['time'].update(final=.05,checkpoint_interval=1,checkpoint_directory=str(out/'checkpoint'));run('checkpoint',seed)
resume=copy.deepcopy(base);resume['time']['restart_from']=str(out/'checkpoint');resumed,_=run('restart',resume)
for key in ['Ts_total','Tf_total','Ts_error','Tf_error']:
    assert abs(resumed[key]-m[key])<2e-9,(key,resumed[key],m[key])
bad=copy.deepcopy(base);bad['time']['order']=1;run('reject-unused-time-order',bad,'Unknown case.time setting')
for value in [0,1.5]:
    bad=copy.deepcopy(base);bad['systems'][0]['equation']['observables'][2]['parameters']['every']=value;run('reject-frequency-'+str(value),bad,'positive integer')
bad=copy.deepcopy(base);bad['systems'][0]['equation']['observables'][2]['parameters'].update(execute_on='output',every=2);run('reject-output-frequency',bad,'step events')
bad=copy.deepcopy(base);bad['systems'][0]['equation']['observables'].append({'name':'balance','type':'equation_balance','test_field':'Ts'});run('reject-incomplete-balance',bad,'complete native role decomposition')
(out/'summary.json').write_text(json.dumps({'status':'passed','program_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'runs':records,'conservation_rows':len(rows)},indent=2));print('Independent application, observation, parameter and restart checks passed',len(records))
