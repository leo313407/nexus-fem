#!/usr/bin/env python3
"""Source-only external lifecycle/YAML integration: values, namespaces and restart."""
import argparse,copy,hashlib,json,pathlib,subprocess,uuid,yaml
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--case',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
out=pathlib.Path(a.output).resolve()/uuid.uuid4().hex;out.mkdir(parents=True);original=yaml.safe_load(pathlib.Path(a.case).read_text());binary=pathlib.Path(a.binary).resolve();rows=[]
def run(d,tag,fail=False):
 d=copy.deepcopy(d);d['meshes'][0]['parallel']=a.ranks>1;dest=out/tag;d['output']['directory']=str(dest);f=out/(tag+'.yaml');f.write_text(yaml.safe_dump(d));cmd=(['mpiexec','-n',str(a.ranks)] if a.ranks>1 else [])+[str(binary),str(f),'--device',a.device,'--device-policy','round_robin_shared','--no-vis','--no-file-vis']
 r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120);(out/(tag+'.log')).write_text(r.stdout);assert (r.returncode!=0 if fail else r.returncode==0),(tag,r.stdout)
 m=json.loads((dest/'metrics.json').read_text());rows.append({'name':tag,'command':cmd,'returncode':r.returncode,'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest()});return m,dest
expected={'u':(2*2.5-.5*2+1)/1.8,'p':(2*(6/1.3)-.5*4+2)/1.9}
for grouped in [True,False]:
 d=copy.deepcopy(original);stem='group' if grouped else 'partition'
 if not grouped:d['solve'].pop('groups')
 m,dest=run(d,stem)
 for field,value in expected.items():
  for f in dest.glob(field+'*.gf'):
   lines=f.read_text().splitlines();start=next(i for i,x in enumerate(lines) if x.startswith('Ordering:'))+1;values=[float(x) for x in lines[start:] if x.strip()];assert values and max(abs(x-value) for x in values)<1e-10,(stem,field,values,value)
 for member,key,index in [('a.b','a%2Eb',0),('a','a',1)]:
  stats=m['systems']['coupled'] if grouped else m['systems'][member];prefix=key+'.' if grouped else ''
  assert stats[prefix+'marker']==3+index and stats[prefix+'qdata']==4+index and stats[prefix+'commits']==2 and stats[prefix+'pending']==0
  assert (dest/key/'physical.txt').is_file(),(stem,member,list(dest.rglob('physical.txt')))
 # The last seed and restarted result use the same namespace/history contract.
 d['time'].update(final=.1,checkpoint_interval=1,checkpoint_directory=str(out/(stem+'-checkpoint')));run(d,stem+'-seed');d['time'].update(final=.2,restart_from=str(out/(stem+'-checkpoint')));restart,_=run(d,stem+'-restart')
 assert restart['time']['accepted_steps']==2
# Stationary callbacks can fail after an earlier member has already published
# a trial observation; both fields and the declared physical state must restore.
for grouped in [True,False]:
 for failing in [0,1]:
  d=copy.deepcopy(original);d.pop('time');d['solve']['mode']='steady'
  if not grouped:d['solve'].pop('groups')
  for i,system in enumerate(d['systems']):system['type']='external_state_member_steady';system['parameters']['fail_observation']=i==failing
  m,dest=run(d,('steady-group' if grouped else 'steady-partition')+'-'+str(failing),True)
  for member,key,index in [('a.b','a%2Eb',0),('a','a',1)]:
   stats=m['systems']['coupled'] if grouped else m['systems'][member];prefix=key+'.' if grouped else ''
   assert stats[prefix+'physical']==0 and stats[prefix+'commits']==0 and stats[prefix+'marker']==index+1
  for field,value in [('u',2),('p',4)]:
   for f in dest.glob(field+'*.gf'):
    lines=f.read_text().splitlines();start=next(i for i,x in enumerate(lines) if x.startswith('Ordering:'))+1;values=[float(x) for x in lines[start:] if x.strip()];assert max(abs(x-value) for x in values)<1e-12,(field,values)
(out/'summary.json').write_text(json.dumps(rows,indent=2));print('external lifecycle/YAML grouped/partitioned/restart qualification passed',out)
