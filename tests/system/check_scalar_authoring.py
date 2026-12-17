#!/usr/bin/env python3
import argparse,copy,hashlib,json,os,pathlib,re,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--examples',required=True);p.add_argument('--output',required=True)
p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--fixtures',action='store_true');a=p.parse_args()
root=pathlib.Path(a.examples);out=pathlib.Path(a.output);out.mkdir(parents=True,exist_ok=True);out=pathlib.Path(__import__("tempfile").mkdtemp(prefix="run-",dir=out));print("evidence_directory="+str(out),flush=True);records=[]
def run(name,c,error=None,expected_exit=1):
 c=copy.deepcopy(c)
 for mesh in c['meshes']:mesh['parallel']=True
 case=out/(name+'.yaml');case.write_text(yaml.safe_dump(c,sort_keys=False));dest=out/name
 cmd=[str(pathlib.Path(a.binary).resolve()),str(case),'--device',a.device,'--no-vis','--no-file-vis','--output',str(dest),'--metrics','metrics.json']
 if a.device=='cuda':cmd+=['--pa']
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 proc=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120);(out/(name+'.log')).write_text(proc.stdout)
 row={'name':name,'command':cmd,'returncode':proc.returncode}
 if error:
  assert proc.returncode==expected_exit and error in proc.stdout,(name,proc.stdout)
  assert 'Transaction rollback incomplete' not in proc.stdout,(name,proc.stdout)
  row['expected_exit']=expected_exit;row['expected_error']=error
  if expected_exit==2:
   data=json.loads((dest/'metrics.json').read_text());state=data['systems']['reaction']
   assert data['exit_code']==2 and data['time']['accepted_steps']==0 and data['time']['step']==0
   assert state['solve_calls']==0 and state['state_accepted_version']==0
   assert state['error']<2e-14 and abs(state['field_global_true_l2_norm']-9.)<2e-13
   row['rejected_state']={'time':data['time'],'field_norm':state['field_global_true_l2_norm'],'error':state['error'],'solve_calls':state['solve_calls'],'accepted_version':state['state_accepted_version']}

 else:
  assert proc.returncode==0,(name,proc.stdout)
  data=json.loads((dest/'metrics.json').read_text());s=next(iter(data['systems'].values()));row['metrics']=s
  for k in ['error','reference_temperature_error','reference_pressure_error']:
   if k in s:assert s[k]<2e-8,(name,k,s[k])
  if 'tangent_direction_relative_error' in s:assert s['tangent_direction_relative_error']<1e-7,(name,s)
 records.append(row);(out/'summary.json').write_text(json.dumps({'binary_sha256':hashlib.sha256(pathlib.Path(a.binary).read_bytes()).hexdigest(),'runs':records},indent=2));print(name,'passed',flush=True)
 return row
if not a.fixtures:
 # An unowned prescribed initial field is a real Accepted material source.
 # A correct JVP alone cannot detect the wrong frozen value.
 external=yaml.safe_load((root/'material-kernel.yaml').read_text())
 exact=2+1/(2*1.6*1.1)
 external['fields'][0]['initial_value']=exact;external['fields'][1]['initial_value']=3.
 external['fields'].append({'name':'environment_T','mesh':'mesh','family':'H1','order':2,'quantity':'temperature','unit':'K','initial_function':'environment'})
 external['coefficients']=[{'name':'environment','type':'LinearTemperature','parameters':{'offset':3.,'slope':0.,'rate':2.}}]
 external['solve']={'mode':'steady'};external['time']={'initial':.5,'final':.6,'dt':.1,'max_steps':1}
 external['systems'][0]['material_state']['temperature']={'field':'environment_T','unit':'K','time_level':'accepted','refresh':'accepted'}
 external['systems'][0]['equation']['kernels'].append({'name':'heat_source','type':'source','test_field':'T','coefficient':1.})
 external['systems'][0]['equation']['observables'][0]['parameters']['expression']=str(exact)
 run('function-external-accepted-source',external)
 external['solve']={'mode':'transient'};external['systems'][0]['type']='transient_composed'
 external['systems'][0]['equation']['kernels'].append({'name':'storage','type':'mass','test_field':'T','trial_field':'T','time_derivative':True})
 cp=out/'external-checkpoint';external['time']={'initial':.5,'final':.6,'dt':.1,'max_steps':1,'checkpoint_interval':1,'checkpoint_directory':str(cp)}
 run('function-external-seed',external)
 manifest=cp/(cp/'latest').read_text().strip()/'manifest.txt';original=manifest.read_text()
 assert 'formula_revision.LinearTemperature ' in original
 restart=copy.deepcopy(external);restart['time'].update(final=.7,max_steps=2,restart_from=str(cp),checkpoint_interval=0)
 manifest.write_text(re.sub(r'(system_metadata \S+ formula_revision\.LinearTemperature )"[^"]*"',r'\1"incompatible"',original))
 run('reject-external-initial-function-revision',restart,'metadata mismatch');manifest.write_text(original)
 run('function-external-restart',restart)
 c=yaml.safe_load((root/'flux.yaml').read_text());run('flux-current',c)
 for mode in ['snapshot','accepted']:
  frozen=copy.deepcopy(c)
  for b in frozen['systems'][0]['material_state'].values():b.update(time_level=mode,refresh='accepted' if mode=='accepted' else 'subsolve')
  frozen['systems'][0]['equation']['kernels'][1]['coefficient']=0.
  run('flux-'+mode+'-material-current-gradient',frozen)
 c=yaml.safe_load((root/'function.yaml').read_text());run('function-initial-boundary-observation',c)
 c['solve']={'mode':'transient'};c['systems'][0]['type']='transient_composed';c['fields'][1]['initial_value']=3.
 c['systems'][0]['equation']['kernels'].append({'name':'storage','type':'mass','test_field':'T','trial_field':'T','time_derivative':True})
 c['time']={'initial':.2,'final':.3,'dt':.1,'max_steps':1,'checkpoint_interval':1,'checkpoint_directory':str(out/'checkpoint')}
 run('function-transient-seed',c)
 cp=out/'checkpoint';manifest=cp/(cp/'latest').read_text().strip()/'manifest.txt';original=manifest.read_text()
 for formula in ['Conductivity','NonlinearFlux','LinearTemperature']:
  assert 'formula_revision.'+formula+' ' in original,(formula,original)
  manifest.write_text(re.sub(r'(system_metadata \S+ formula_revision\.'+formula+r' )"[^"]*"',r'\1"incompatible"',original))
  restart=copy.deepcopy(c);restart['time'].update(final=.4,max_steps=2,restart_from=str(cp),checkpoint_interval=0);run('reject-revision-'+formula,restart,'metadata mismatch')
  manifest.write_text(original)
 restart=copy.deepcopy(c);restart['time'].update(final=.4,max_steps=2,restart_from=str(cp),checkpoint_interval=0);run('function-restart',restart)
else:
 c=yaml.safe_load((root/'reaction.yaml').read_text());c['fields'][0]['initial_value']=1.
 k=c['systems'][0]['equation']['kernels'][0];k.update(type='VersionedReaction',parameters={},bindings={'u':{'field':'u','unit':'1','time_level':'current'}})
 c['systems'][0]['type']='transient_composed';c['systems'][0]['equation']['kernels'].append({'name':'storage','type':'mass','test_field':'u','trial_field':'u','time_derivative':True})
 cp=out/'checkpoint';c['solve']={'mode':'transient'};c['time']={'initial':0.,'final':.1,'dt':.1,'max_steps':1,'checkpoint_interval':1,'checkpoint_directory':str(cp)}
 bad=copy.deepcopy(c);bad['solve']={'mode':'steady'};run('reject-steady-workflow-with-uninitialized-history',bad,'steady workflow cannot execute transient system',expected_exit=2)
 run('strict-version-seed',c);manifest=cp/(cp/'latest').read_text().strip()/'manifest.txt';original=manifest.read_text()
 assert 'formula_revision.VersionedReaction "2"' in original
 restart=copy.deepcopy(c);restart['time'].update(final=.2,max_steps=2,restart_from=str(cp),checkpoint_interval=0);run('strict-version-restart',restart)
 lines=[]
 for line in original.splitlines():
  if 'formula_revision.VersionedReaction ' in line:continue
  if line.startswith('metadata_count '):parts=line.split();parts[-1]=str(int(parts[-1])-1);line=' '.join(parts)
  lines.append(line)
 manifest.write_text('\n'.join(lines)+'\n');run('reject-missing-revision',restart,'lacks system metadata: formula_revision.VersionedReaction');manifest.write_text(original)
print('Scalar authoring qualification passed',len(records))
