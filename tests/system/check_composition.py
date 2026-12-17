#!/usr/bin/env python3
"""YAML selects actual terms: add/remove/rebind, finite item families and errors."""
import argparse,copy,hashlib,json,math,os,pathlib,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--external',action='store_true');a=p.parse_args()
out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);root=pathlib.Path(__file__).resolve().parents[2];records=[]
def run(name,config,expected=None,error=None,extra=()):
 c=copy.deepcopy(config);c['runtime']={'device':a.device};case=out/(name+'.yaml');case.write_text(yaml.safe_dump(c,sort_keys=False));dest=out/name
 cmd=[a.binary,str(case),'--output',str(dest),'--no-vis','--no-file-vis']+list(extra)
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180);(out/(name+'.log')).write_text(r.stdout)
 record={'case':name,'command':cmd,'returncode':r.returncode,'input_sha256':hashlib.sha256(case.read_bytes()).hexdigest()};records.append(record)
 if error:
  assert r.returncode and error.lower() in r.stdout.lower(),(name,error,r.stdout)
  return
 assert r.returncode==0,(name,r.stdout)
 metrics=json.loads((dest/'metrics.json').read_text());s=metrics['systems'][c['systems'][0]['name']]
 if expected is not None:
  for k,value in expected.items():assert abs(s[k]-value)<1e-8,(name,k,s[k],value)
 record['metrics']={k:v for k,v in s.items() if isinstance(v,(float,int))}
 return metrics
if a.external:
 c=yaml.safe_load((root/'tests/sdk/advanced/composed-material.yaml').read_text());m=run('external-material-items',c,{'reference_temperature_error':0.,'reference_pressure_error':0.});assert m['systems']['transport']['tangent_direction_relative_error']<1e-7
 for name,change,error in [
  ('missing-port',lambda k:k['bindings'].pop('temperature'),'Missing contribution binding'),
  ('wrong-port',lambda k:k['bindings'].update(typo=k['bindings']['temperature']),'Unknown contribution binding'),
  ('wrong-space',lambda k:k['bindings']['temperature'].update(field='p'),'unit mismatch'),
  ('unknown-parameter',lambda k:k.update(parameters={'hidden_source':1}),'Unknown component parameter')]:
  bad=copy.deepcopy(c);change(bad['systems'][0]['equation']['kernels'][0]);run(name,bad,error=error)
else:
 c={'case_version':3,'modules':['diffusion'],'meshes':[dict(name='mesh',nx=3,ny=3,parallel=True)],'fields':[dict(name='u',mesh='mesh',family='H1',order=1)],'systems':[dict(name='equation',type='composed',solver=dict(type='cg',preconditioner='jacobi',relative_tolerance=1e-12,max_iterations=300),equation=dict(fields=['u'],kernels=[dict(name='flux',type='diffusion',test_field='u',trial_field='u',coefficient=1),dict(name='reaction_a',type='mass',test_field='u',trial_field='u',coefficient=1),dict(name='reaction_b',type='mass',test_field='u',trial_field='u',coefficient=2),dict(name='forcing',type='source',test_field='u',coefficient=6)],observables=[dict(name='mean',type='mean',test_field='u')]))],'visualization':{'enabled':False}}
 m=run('all-terms',c,{'mean':2.});s=m['systems']['equation']
 assert s['plan_calls_native_fused_groups']==1 and s['plan_calls_pc_native_form_reuse']==1,s
 host=copy.deepcopy(c);forcing=host['systems'][0]['equation']['kernels'][-1];forcing.pop('coefficient');forcing['parameters']={'expression':'6','host_projection':True};run('host-expression-projection',host,{'mean':2.})
 bad=copy.deepcopy(c);bad['systems'][0]['equation']['kernels'][0]['parameters']={'host_projection':True};run('invalid-host-projection',bad,error='host_projection requires an inline expression')
 timed=copy.deepcopy(c);timed['fields'][0]['initial_value']=0;timed['solve']={'mode':'transient'};timed['time']=dict(initial=0,final=.2,dt=.1,max_steps=2);timed['systems'][0].update(type='transient_composed',execution={'bdf_order':1})
 timed['systems'][0]['equation']['kernels']=[dict(name='storage',type='mass',test_field='u',trial_field='u',time_derivative=True)]
 timed['systems'][0]['equation']['boundary_conditions']=[dict(name='flux',type='neumann',field='u',parameters={'expression':'t'})]
 run('time-boundary-refresh',timed,{'mean':.12})
 v=copy.deepcopy(c);v['systems'][0]['equation']['kernels'].pop(2);run('remove-term',v,{'mean':6.})
 v=copy.deepcopy(c);v['systems'][0]['equation']['kernels'].append(dict(name='more_forcing',type='source',test_field='u',coefficient=3));run('add-term',v,{'mean':3.})
 v=copy.deepcopy(c);v['fields'].append(dict(name='v',mesh='mesh',family='H1',order=1));e=v['systems'][0]['equation'];e['fields']=['u','v'];e['kernels']=[dict(name='u_mass',type='mass',test_field='u',trial_field='u'),dict(name='v_mass',type='mass',test_field='v',trial_field='v'),dict(name='forcing',type='source_family',fields=['u','v'],parameters={'values':[1,4]})];e['observables']=[dict(name='u_mean',type='mean',test_field='u'),dict(name='v_mean',type='mean',test_field='v')];run('family',v,{'u_mean':1,'v_mean':4})
 flat=copy.deepcopy(v);flat['systems'][0]['equation']['kernels'].pop();flat['systems'][0]['equation']['kernels'] += [dict(name='u_source',type='source',test_field='u',coefficient=1),dict(name='v_source',type='source',test_field='v',coefficient=4)];run('flat-equivalent',flat,{'u_mean':1,'v_mean':4})
 for name,change,error in [
  ('duplicate-instance',lambda e:e['kernels'].append(e['kernels'][0]),'Duplicate contribution instance'),
  ('unknown-type',lambda e:e['kernels'][0].update(type='missing_item'),'Unknown contribution'),
  ('unknown-parameter',lambda e:e['kernels'][0].update(parameters={'typo':1}),'Unknown component parameter'),
  ('wrong-type',lambda e:e['kernels'][0].update(parameters={'values':'bad'}),'wrong type'),
  ('unsupported-native-rule',lambda e:e['kernels'][0].update(integration_order=7),'Explicit quadrature requires a local response'),
  ('unsupported-native-fp32',lambda e:e['kernels'][0].update(mixing_precision='fp32'),'requires a structured'),
  ('source-is-not-storage',lambda e:e['kernels'][3].update(time_derivative=True),'requires a bilinear'),
  ('bad-field',lambda e:e['kernels'][0].update(trial_field='missing'),'unknown field'),
  ('unknown-setting',lambda e:e['kernels'][0].update(implicit_physics=True),'Unknown contribution setting')]:
  bad=copy.deepcopy(c);change(bad['systems'][0]['equation']);run(name,bad,error=error)
 for name in ['conduction','transient','eigen']:
  m=run(name,yaml.safe_load((root/'tests/system/cases/composition'/f'{name}.yaml').read_text()))
  if name=='conduction':assert m['systems']['conduction']['error']<1e-9
 # Compatible local contributions retain individual material bases but share
 # the final test-space integration. Half + half is the original weak form.
 heat=yaml.safe_load((root/'tests/system/cases/composition/conduction.yaml').read_text())
 heat['systems'][0].setdefault('execution', {})['check_tangent']=True
 flux=heat['systems'][0]['equation']['kernels'][0];flux['parameters']['conductivity']=.5;flux['attributes']=[1]
 other=copy.deepcopy(flux);other['name']='second_flux';heat['systems'][0]['equation']['kernels'].insert(1,other)
 m=run('combined-local-contributions',heat);s=m['systems']['conduction']
 assert s['error']<1e-9 and s['tangent_direction_relative_error']<1e-7
 assert s['local_combined_groups']==1 and s['local_combined_contributions']==2 and s['plan_calls_local_group_integrations']>0
 if a.device=='cpu' and a.ranks==1:
  heat['meshes'][0]['parallel']=False
  m=run('assembled-combined-local',heat,extra=['--execution','conduction.tangent=assembled']);assert m['systems']['conduction']['error']<1e-9
if not a.external:
 # A native frozen material must restore parallel true DOFs through the same
 # public state view as every other module. The prior/current T differ by 600.
 q=copy.deepcopy(c);q['modules']=['neutronics'];q['fields']=[dict(name=x,mesh='mesh',family='H1',order=1,initial_value=300 if x=='T' else 0,**({'quantity':'temperature','unit':'K'} if x=='T' else {'quantity':'neutron_flux','unit':'1/(m2 s)'})) for x in ['T','fast','thermal']]
 state=copy.deepcopy(q['systems'][0]);state['name']='state';state['equation']['fields']=['T'];state['equation']['kernels']=[dict(name='mass',type='mass',test_field='T',trial_field='T'),dict(name='source',type='source',test_field='T',coefficient=900)];state['equation']['observables']=[]
 transport=dict(name='transport',type='composed',solver=dict(type='gmres',preconditioner='block_diagonal',relative_tolerance=1e-12,max_iterations=100),equation=dict(fields=['fast','thermal'],kernels=[dict(name='material',type='neutronics.two_group.absorption',fields=['fast','thermal'],bindings={'temperature':dict(field='T',unit='K',time_level='accepted')},parameters={'diffusion':[1,1],'nu_fission':[0,0],'neutron_speed':[1,1],'downscatter':0.,'absorption':[2,4],'temperature_coefficients':[0,0,.001,.001,0,0,0],'reference_temperature':300}),dict(name='forcing',type='source_family',fields=['fast','thermal'],parameters={'values':[2,4]})],observables=[dict(name=x+'_mean',type='mean',test_field=x) for x in ['fast','thermal']]))
 q['systems']=[state,transport];m=run('native-material-accepted-source',q)
 for x in ['fast','thermal']:assert abs(m['systems']['transport'][x+'_mean']-1)<1e-9
 q['systems'][1]['equation']['kernels'][0]['bindings']['temperature']['time_level']='snapshot';m=run('native-material-frozen-source',q)
 for x in ['fast','thermal']:assert abs(m['systems']['transport'][x+'_mean']-math.exp(-.6))<1e-9
 for name,patch,error in [('history',{'time_level':'history'},'History is not supported'),('setup',{'refresh':'setup'},'Unsupported direct FieldRead refresh'),('component',{'component':7},'component must be zero'),('source',{'source':'different'},'Ambiguous direct field source')]:
  invalid=copy.deepcopy(q);invalid['systems'][1]['equation']['kernels'][0]['bindings']['temperature'].update(patch);run('invalid-native-binding-'+name,invalid,error=error)
 n=yaml.safe_load((root/'examples/neutronics/material-coupling-items.yaml').read_text());m=run('physical-coupling-material',n,{'temperature_mean':5/3,'flux_mean':1});assert m['systems']['equation']['tangent_direction_relative_error']<1e-7
 frozen=copy.deepcopy(n);frozen['systems'][0]['equation']['kernels'][3]['material_state']={'temperature':dict(field='T',unit='K',time_level='accepted'),'flux':dict(field='phi',unit='1/(m2 s)',time_level='current')};run('accepted-coupling-temperature',frozen,{'temperature_mean':1.6,'flux_mean':1})
 if a.device=='cpu' and a.ranks==1:
  serial=copy.deepcopy(n);serial['meshes'][0]['parallel']=False;run('assembled-coupling-material',serial,{'temperature_mean':5/3,'flux_mean':1},extra=['--execution','equation.tangent=assembled'])
 if a.device=='cpu' and a.ranks==2:run('unsupported-parallel-assembled',n,error='serial CPU/full',extra=['--execution','equation.tangent=assembled'])
 e=yaml.safe_load((root/'tests/system/cases/composition/eigen.yaml').read_text());e.pop('solve');m=run('auto-eigen-role',e);assert m['solve_mode']=='eigenvalue'
 e['solve']={'mode':'steady'};m=run('explicit-steady-over-role',e);assert m['solve_mode']=='steady'
(out/'summary.json').write_text(json.dumps({'binary_sha256':hashlib.sha256(pathlib.Path(a.binary).read_bytes()).hexdigest(),'records':records},indent=2));print('composition qualification passed')
