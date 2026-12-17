#!/usr/bin/env python3
"""Execute manufactured problems against one recorded SDK application identity."""
import argparse,hashlib,json,math,os,pathlib,subprocess,time,yaml
p=argparse.ArgumentParser();p.add_argument('--exe',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args();root=pathlib.Path(__file__).resolve().parents[2];exe=pathlib.Path(a.exe).resolve();out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);identity=hashlib.sha256(exe.read_bytes()).hexdigest();rows=[]
for problem,orders in [('pressure',[1,2]),('energy',[1,2]),('precursor',[0])]:
 for order in orders:
  group=[]
  for n in [4,8,16]:
   name=f'{problem}-mms-q{order}-n{n}';original=root/'examples/simplified-pwr/validation'/(name+'.yaml');d=yaml.safe_load(original.read_text());dest=out/name;d['output']['directory']=str(dest);d['runtime']['device']=a.device;case=out/(name+'.yaml');case.write_text(yaml.safe_dump(d,sort_keys=False));cmd=(['mpiexec','-n',str(a.ranks)] if a.ranks>1 else [])+[str(exe),str(case),'--no-vis','--no-file-vis'];start=time.monotonic();r=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=180);(out/(name+'.log')).write_text(r.stdout);row=dict(name=name,exe_sha256=identity,input_sha256=hashlib.sha256(case.read_bytes()).hexdigest(),command=cmd,returncode=r.returncode,wall_seconds=time.monotonic()-start);rows.append(row)
   if r.returncode: (out/'summary.json').write_text(json.dumps(rows,indent=2));raise RuntimeError(name+' failed: '+r.stdout[-2000:])
   m=json.loads((dest/'metrics.json').read_text());s=m['systems'][{'pressure':'pressure','energy':'fluid','precursor':'precursor'}[problem]];row['l2_error']=s['error'];row['free_residual_l2']=s['balance.free_residual_l2'];group.append(row['l2_error']);print(name,row['l2_error'],flush=True);(out/'summary.json').write_text(json.dumps(rows,indent=2))
  rates=[math.log(group[i]/group[i+1],2) for i in range(2)];rows[-1]['rates']=rates;assert min(rates)>(.99 if problem=='precursor' else order+.8 if problem=='energy' else order+.6),(problem,order,rates)
  if problem=='precursor':
   for n,error in zip([4,8,16],group):
    assert abs(error/(math.sqrt(20)*1e17/n)-1)<1e-12,(n,error)
assert hashlib.sha256(exe.read_bytes()).hexdigest()==identity,'Executable changed during qualification'
(out/'summary.json').write_text(json.dumps(rows,indent=2));print('Pressure, energy and L2/Q0 precursor manufactured convergence passed',flush=True)
