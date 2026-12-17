#!/usr/bin/env python3
"""Run an immutable complete card and record its executable/input identities."""
import argparse,hashlib,json,os,pathlib,signal,subprocess,threading,time,yaml
p=argparse.ArgumentParser();p.add_argument('exe');p.add_argument('input');p.add_argument('output');p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--timeout',type=float,default=1800);p.add_argument('--no-file-vis',action='store_true');a=p.parse_args();exe=pathlib.Path(a.exe).resolve();out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);source=pathlib.Path(a.input).resolve();d=yaml.safe_load(source.read_text());d['output']['directory']=str(out/'run');d['runtime']['device']=a.device;d['runtime']['device_policy']='round_robin_shared';card=out/'input.yaml';card.write_text(yaml.safe_dump(d,sort_keys=False));digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();row=dict(executable=str(exe),executable_sha256=digest(exe),source_input=str(source),source_sha256=digest(source),executed_input_sha256=digest(card));cmd=(['mpiexec','-n',str(a.ranks)] if a.ranks>1 else [])+[str(exe),str(card),'--no-vis']+(['--no-file-vis'] if a.no_file_vis else []);row['command']=cmd;(out/'identity.json').write_text(json.dumps(row,indent=2));start=time.monotonic()
with (out/'run.log').open('w') as log:
 expired=[]
 process=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
 def timeout():
  expired.append(True)
  try:os.killpg(process.pid,signal.SIGKILL)
  except ProcessLookupError:pass
 timer=threading.Timer(a.timeout,timeout);timer.daemon=True;timer.start()
 try:code=process.wait()
 finally:timer.cancel()
 row['returncode']=124 if expired else code
 row['wall_clock_method']='monotonic process launch through blocking waitpid; deadline watchdog'
row['wall_seconds']=time.monotonic()-start;row['executable_unchanged']=digest(exe)==row['executable_sha256'];(out/'identity.json').write_text(json.dumps(row,indent=2));print(json.dumps(row,indent=2));raise SystemExit(row['returncode'] or (0 if row['executable_unchanged'] else 125))
