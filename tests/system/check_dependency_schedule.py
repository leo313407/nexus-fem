#!/usr/bin/env python3
"""Numerical qualification of declaration-first scheduling, not just graph metadata."""
import argparse,copy,hashlib,json,math,pathlib,re,subprocess,uuid,yaml
p=argparse.ArgumentParser();p.add_argument('--fixture',required=True);p.add_argument('--nexus',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
base_out=pathlib.Path(a.output).resolve();out=base_out/uuid.uuid4().hex
out.mkdir(parents=True);(base_out/'last-run.txt').write_text(str(out)+'\n');records=[]
def base(names=('u','v','w')):
 return {'case_version':3,'modules':['schedule_fixture'],'meshes':[{'name':'mesh','nx':2,'ny':2,'parallel':a.ranks>1}],
 'fields':[{'name':n,'mesh':'mesh','family':'H1','order':1,'unit':'1','quantity':'scalar','initial_value':2*(i+1)} for i,n in enumerate(names)],
 'systems':[], 'coupling':{'scheme':'auto','max_iterations':100,'relative_tolerance':1e-10,'relaxation':1},
 'solve':{'mode':'steady'},'visualization':{'enabled':False},'output':{'metrics':'metrics.json'}}
def eq(name,inp=None,c=0,f=1,layer='snapshot',material=False,transient=False):
 return {'name': name, 'type': 'schedule_transient' if transient else 'schedule_scalar', 'assembly': 'auto', 'equation': {'fields': [name], 'kernels': []}, 'solver': {'type': 'gmres', 'relative_tolerance': 1e-13, 'absolute_tolerance': 1e-14, 'max_iterations': 100}, 'parameters': {'input': inp or name, 'feedback': c, 'forcing': f, 'layer': layer, 'material': material}, 'execution': {'bdf_order': 1}}
def run(name,d,expected=None,error=None,binary=None):
 binary=pathlib.Path(binary or a.fixture).resolve();d=copy.deepcopy(d);dest=out/name
 d['output']['directory']=str(dest);f=out/(name+'.yaml');f.write_text(yaml.safe_dump(d))
 cmd=(['mpiexec','-n',str(a.ranks)] if a.ranks>1 else [])+[str(binary),str(f),'--device',a.device,'--device-policy','round_robin_shared','--no-vis','--no-file-vis']
 r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120);(out/(name+'.log')).write_text(r.stdout)
 row={'name':name,'command':cmd,'sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'returncode':r.returncode}
 if error is not None:assert r.returncode and error in r.stdout,(name,r.stdout)
 else:
  assert r.returncode==0,(name,r.stdout)
  m=json.loads((dest/'metrics.json').read_text());row['schedule']=m['dependency_schedule'];row['picard_iterations']=m['picard_iterations']
  for system,value in (expected or {}).items():
   # Auto monolithic groups prefix the member's diagnostics.
   found=[s.get('sample_'+system,s.get(system+'.sample_'+system)) for n,s in m['systems'].items() if n==system or system in next((x['members'] for x in row['schedule']['nodes'] if x['name']==n),[])]
   assert len(found)==1 and found[0] is not None and abs(found[0]-value)<2e-8,(name,system,found,value)
  row['systems']=m['systems']
 records.append(row);(out/'summary.json').write_text(json.dumps(records,indent=2));print(name,'passed',flush=True)
 return row if error is not None else m
# Reversed chain: upstream is last in YAML, downstream must be solved only once.
d=base();d['systems']=[eq('w','v',.5,1),eq('v','u',.5,1),eq('u',f=2)]
m=run('reversed_chain',d,{'u':2,'v':2,'w':2});assert m['picard_iterations']==0
assert [m['dependency_schedule']['nodes'][b['nodes'][0]]['name'] for b in m['dependency_schedule']['blocks']]==['u','v','w']
# Cycle plus one downstream node: SCCs have separate numerical scopes.
d=base();d['systems']=[eq('w','v',.5,1),eq('v','u',.25,1),eq('u','v',.5,1)]
u=1.5/.875;v=1+.25*u
m=run('fieldread_cycle',d,{'u':u,'v':v,'w':1+.5*v});assert m['picard_iterations']>1
assert [b['cyclic'] for b in m['dependency_schedule']['blocks']]==[True,False]
assert m['systems']['w']['solves_w']==1 and m['systems']['u']['solves_u']>1
# A solved subproblem has a tiny linear residual while the refreshed coupled
# equations still have a defect. Check the global FE residual, including MPI
# shared-node assembly, against the independently known constant-load vector.
monitored=base(('u','v'));monitored['systems']=[eq('v','u',.25,1),eq('u','v',.5,1)]
plain=run('unmonitored_norm_reference',monitored,{'u':u,'v':v})
monitored['coupling']['monitor_residual']=True
norm_result=run('monitored_norm',monitored,{'u':u,'v':v})
assert norm_result['picard_iterations']==plain['picard_iterations']
norm_rows=re.findall(r'iteration (\d+):.*scaled_residual_l2=([^,]+), initial_residual_l2=([^,]+), normalized_residual_l2=([^,]+)',(out/'monitored_norm.log').read_text())
assert len(norm_rows)>2 and int(norm_rows[0][0])==0
# On a 2x2 Q1 unit square, the assembled unit-load vector has norm 3/8.
initial=3/8*math.sqrt(1+2.5**2);first=3/8*.0625
assert abs(float(norm_rows[0][1])/initial-1)<1e-10
assert abs(float(norm_rows[1][1])/first-1)<1e-10
assert abs(float(norm_rows[1][3])-first/initial)<1e-10
# Independent constant-field algebra distinguishes member damping from whole-sweep
# damping. Initial (u,v)=(2,4), solve v then u. With omega=1/2:
# member fixed -> (2.1875,2.75); fixed_sweep -> (1.875,2.75).
# First Anderson sweep has no history and must equal the latter map.
first_states={'fixed':(2.1875,2.75),'fixed_sweep':(1.875,2.75),'anderson':(1.875,2.75)}
for method,(first_u,first_v) in first_states.items():
 damped=copy.deepcopy(monitored)
 damped['coupling'].update(relaxation=.5,relaxation_method=method)
 m=run('damping_placement_'+method,damped,{'u':u,'v':v})
 assert m['picard_relaxation_method']==method
 curve=re.findall(r'iteration (\d+):.*scaled_residual_l2=([^,]+)',(out/('damping_placement_'+method+'.log')).read_text())
 assert int(curve[1][0])==1
 expected=3/8*math.sqrt((first_u-.5*first_v-1)**2+(first_v-.25*first_u-1)**2)
 assert abs(float(curve[1][1])/expected-1)<1e-10,(method,curve[1],expected)
invalid=copy.deepcopy(monitored);invalid['coupling']['relaxation_method']='fixed_sweepp'
run('unknown_relaxation_method',invalid,error='case.coupling.relaxation_method must be')
# Whole-sweep damping retains BDF Accepted/History semantics and checkpoint identity.
sweep=base(('u','v'));sweep['systems']=[eq('v','u',.25,1,transient=True),eq('u','v',.5,1,transient=True)]
sweep['solve']['mode']='transient';sweep['time']=dict(initial=0.,final=.2,dt=.1,max_steps=2)
sweep['coupling'].update(relaxation=.5,relaxation_method='fixed_sweep',monitor_residual=True)
su,sv=2.,4.
for _ in range(2):
 ru,rv=1+10*su,1+10*sv;su=(11*ru+.5*rv)/(121-.125);sv=(rv+.25*su)/11
run('sweep_transient_continuous',sweep,{'u':su,'v':sv})
sweep_seed=copy.deepcopy(sweep)
sweep_seed['time'].update(final=.1,checkpoint_interval=1,checkpoint_directory=str(out/'sweep-checkpoint'))
run('sweep_transient_seed',sweep_seed)
sweep_restart=copy.deepcopy(sweep)
sweep_restart['time']['restart_from']=str(out/'sweep-checkpoint')
run('sweep_transient_restart',sweep_restart,{'u':su,'v':sv})
sweep_restart['coupling']['relaxation_method']='fixed'
run('sweep_checkpoint_method_mismatch',sweep_restart,error='Checkpoint case fingerprint mismatch')
# Explicit single sweep remains an explicit approximation policy.
single=copy.deepcopy(d);single['coupling']['scheme']='staggered_once'
m=run('explicit_once',single,{'v':1.5,'u':1.75,'w':1.75});assert m['picard_iterations']==0
# Material Snapshot cycles partition; required Current material inputs auto-select a common group.
for layer in ['snapshot','current','accepted']:
 d=base(('u','v'));d['systems']=[eq('v','u',.25,1,layer,True),eq('u','v',.5,1,layer,True)]
 expected={'u':3,'v':1.5} if layer=='accepted' else {'u':u,'v':v}
 m=run('material_'+layer,d,expected)
 assert (m['picard_iterations']>0)==(layer=='snapshot')
 if layer=='current':assert len(m['dependency_schedule']['nodes'])==1
 if layer=='accepted':assert not any(b['cyclic'] for b in m['dependency_schedule']['blocks'])
d=base(('u','v'));d['systems']=[eq('v','u',.25,1,'current',True),eq('u','v',.5,1,'current',True)]
d['systems'][0]['parameters']['lifecycle']=True
run('lifecycle_guard',d,error='group-aware lifecycle adapter')
d['systems'][0]['parameters'].pop('lifecycle');d['solve']['groups']=[{'name':'isolated','equations':['u']}]
run('explicit_group_current_boundary',d,error='Current material dependency crosses an explicit solve-group boundary')
# A mixed loop has one direct FieldRead and one explicitly bound transfer.
for transient in [False,True]:
 d=base(('u','v'));d['systems']=[eq('v',transient=transient),eq('u','v',.5,1,transient=transient)]
 d['systems'][0]['parameters'].update(transfer_input='from_u',transfer_feedback=.25)
 d['coupling']['transfers']=[{'source':'u','target':'v','source_field':'u','target_field':'v','input':'from_u','frequency':'per_iteration','method':'same_topology'}]
 expected={'u':u,'v':v}
 if transient:
  d['solve']['mode']='transient';d['time']={'initial':0,'final':.1,'dt':.1,'max_steps':1}
  x=(11*21+.5*41)/(121-.125);expected={'u':x,'v':(41+.25*x)/11}
 m=run('mixed_transient' if transient else 'mixed_steady',d,expected);assert m['picard_iterations']>1
# Accepted and frozen self-inputs are numerically different from current values.
for refresh,wanted,iterated in [('subsolve',4.,False),('per_iteration',2.,True)]:
 d=base(('u',));d['fields'][0]['initial_value']=6;d['systems']=[eq('u','u',.5,1)]
 d['systems'][0]['parameters']['read_refresh']=refresh
 m=run('direct_self_'+refresh,d,{'u':wanted});assert (m['picard_iterations']>1)==iterated
# A small relaxed update cannot hide a large unrelaxed fixed-point defect.
d=base(('u',));d['fields'][0]['initial_value']=6;d['systems']=[eq('u','u',.5,1)]
d['systems'][0]['parameters']['read_refresh']='per_iteration'
d['coupling'].update(max_iterations=2,relaxation=1e-12,relative_tolerance=1e-8)
run('tiny_relaxation_rejected',d,error='')
assert records[-1]['returncode']!=0
sweep_tiny=copy.deepcopy(d);sweep_tiny['coupling'].update(relaxation_method='fixed_sweep',monitor_residual=True)
run('tiny_sweep_relaxation_rejected',sweep_tiny,error='')
small_log=(out/'tiny_sweep_relaxation_rejected.log').read_text()
small_rows=re.findall(r'iteration (\d+): update=([^,]+), fixed-point defect=([^,]+)',small_log)
assert small_rows and int(small_rows[-1][0])==2
assert float(small_rows[-1][1])<1e-8 and float(small_rows[-1][2])>1e-2
for transient in [False,True]:
 d=base(('u',));d['fields'][0]['initial_value']=6;d['systems']=[eq('u',transient=transient)];d['systems'][0]['parameters'].update(transfer_input='self',transfer_feedback=.5)
 d['coupling']['transfers']=[dict(source='u',target='u',source_field='u',target_field='u',input='self',frequency='per_iteration',method='same_topology')]
 expected=2.
 if transient:d['solve']['mode']='transient';d['time']=dict(initial=0,final=.1,dt=.1,max_steps=1);expected=61/10.5
 m=run('self_transfer_transient' if transient else 'self_transfer_steady',d,{'u':expected});assert m['picard_iterations']>1
 fixed=copy.deepcopy(d);fixed['coupling']['transfers'][0]['frequency']='per_step';wanted=(61+3)/11 if transient else 4.
 m=run('fixed_self_transient' if transient else 'fixed_self_steady',fixed,{'u':wanted});assert m['picard_iterations']==0
 if not transient:
  grouped=copy.deepcopy(d);grouped['fields'].append(dict(name='v',mesh='mesh',family='H1',order=1,unit='1',quantity='scalar'));grouped['systems'].append(eq('v'));grouped['solve']['groups']=[dict(name='both',equations=['u','v'])]
  run('group_internal_transfer_guard',grouped,error='Transfer derivatives inside a monolithic solve group')
d=base(('u',));d['systems']=[eq('u','u',.5,1,'accepted',True)]
run('accepted_self',d,{'u':2})
d['fields'][0]['initial_value']=6
run('accepted_self_distinct',d,{'u':4})
# Transient auto must see FieldRead and material cycles with NO explicit transfers.
for material,layer in [(False,'snapshot'),(True,'snapshot'),(True,'current')]:
 d=base(('u','v'));d['solve']['mode']='transient';d['time']={'initial':0,'final':.2,'dt':.1,'max_steps':2}
 d['systems']=[eq('v','u',.25,1,layer,material,True),eq('u','v',.5,1,layer,material,True)]
 x,y=2,4
 for _ in range(2):
  rhsu=1+10*x;rhsv=1+10*y;x=(11*rhsu+.5*rhsv)/(121-.125);y=(rhsv+.25*x)/11
 name='transient_current_group' if layer=='current' else 'transient_material_cycle' if material else 'transient_fieldread_cycle'
 m=run(name,d,{'u':x,'v':y})
 assert (m['picard_iterations']>1)==(layer=='snapshot')
 if layer=='current':
  assert len(m['dependency_schedule']['nodes'])==1
  d['time'].update(final=.1,checkpoint_interval=1,checkpoint_directory=str(out/'current-group-checkpoint'))
  run('current_group_seed',d)
  d['time'].update(final=.2,restart_from=str(out/'current-group-checkpoint'))
  restarted=run('current_group_restart',d,{'u':x,'v':y})
  assert restarted['time']['accepted_steps']==2
# Accepted producer source remains the last globally accepted step during sweeps.
d=base(('u','v'));d['solve']['mode']='transient';d['time']={'initial':0,'final':.2,'dt':.1,'max_steps':2}
d['systems']=[eq('v','u',.5,1,'accepted',True,True),eq('u',f=10,transient=True)]
x,y=2,4
for _ in range(2):old=x;x=(10+10*x)/11;y=(1+.5*old+10*y)/11
m=run('transient_accepted_source',d,{'u':x,'v':y});assert m['picard_iterations']==0
# A direct read cannot merely claim a setup/per_step frozen storage plane.
for refresh in ['setup','per_step']:
 d=base(('u','v'));d['systems']=[eq('u','v',.5,1),eq('v')];d['systems'][0]['parameters']['read_refresh']=refresh
 run('unsupported_direct_'+refresh,d,error='Unsupported direct FieldRead refresh')
# Ambiguous ownership and unsupported Current transfer differentiation fail clearly.
d=base(('u','v'));d['systems']=[eq('u'),eq('v')];d['systems'][1]['equation']['fields']=['u']
run('duplicate_owner',d,error='multiple equation owners')
# An external transfer still addresses an original member of an auto-selected group.
d=base();d['systems']=[eq('v','u',.25,1,'current',True),eq('u','v',.5,1,'current',True),eq('w',f=2)]
d['systems'][1]['parameters'].update(transfer_input='from_w',transfer_feedback=.25)
d['coupling']['transfers']=[dict(source='w',target='u',source_field='w',target_field='u',input='from_w',frequency='per_iteration',method='same_topology')]
m=run('external_transfer_group_member',d,{'u':2/.875,'v':1+.25*2/.875,'w':2})
assert m['picard_iterations']==0 and len(m['dependency_schedule']['nodes'])==2
# A late cyclic sweep rejection restores both member fields and accepted time.
d=base(('u','v'));d['systems']=[eq('v','u',.25,1,transient=True),eq('u','v',.5,1,transient=True)]
d['solve']['mode']='transient';d['time']=dict(initial=0.,final=.1,dt=.1,max_steps=1)
d['coupling']['fault_injection']=dict(rank=a.ranks-1,subsystem='u',iteration=2)
run('cyclic_rejection',d,error='rejected collectively')
m=json.loads((out/'cyclic_rejection/metrics.json').read_text())
assert m['time']['accepted_steps']==0 and m['time']['attempted_steps']==1
assert m['picard_failure_location']==f'rank={a.ranks-1},subsystem=u,iteration=2'
for name,value in [('u',2),('v',4)]:
 f=m['systems'][name];assert abs(f['field_global_true_l2_norm']/f['global_true_dofs']**.5-value)<1e-12,(name,f)
sweep_fault=copy.deepcopy(d)
sweep_fault['coupling'].update(relaxation_method='fixed_sweep',relaxation=.5)
run('sweep_cyclic_rejection',sweep_fault,error='rejected collectively')
m=json.loads((out/'sweep_cyclic_rejection/metrics.json').read_text())
assert m['time']['accepted_steps']==0 and m['time']['attempted_steps']==1
assert m['picard_failure_location']==f'rank={a.ranks-1},subsystem=u,iteration=2'
for name,value in [('u',2),('v',4)]:
 f=m['systems'][name];assert abs(f['field_global_true_l2_norm']/f['global_true_dofs']**.5-value)<1e-12,(name,f)
# Coefficient/transfer cycle, with a separate Accepted plane, uses main executable.
def transferred(layer='snapshot',freq='per_iteration'):
 d=base(('u','v'));d['modules']=['diffusion'];d['coefficients']=[]
 for target,source,c in [('u','v',.5),('v','u',.25)]:
  cname='from_'+source
  d['coefficients'].append({'name':cname,'type':'coupled_expression','expression':f'1+{c}*external_value','dependencies':{'external_value':{'system':source,'input':cname,'time_level':layer}}})
  d['systems'].append({'name':target,'equation':{'fields':[target],'kernels':[{'name':'mass','type':'mass','test_field':target,'trial_field':target,'coefficient':1},{'name':'source','type':'source','test_field':target,'coefficient':cname}]},'solver':{'relative_tolerance':1e-13,'absolute_tolerance':1e-14}})
  d['coupling'].setdefault('transfers',[]).append({'source':source,'target':target,'source_field':source,'target_field':target,'input':cname,'frequency':freq,'method':'same_topology'})
 return d
for layer in ['snapshot','accepted']:
 d=transferred(layer);m=run('transfer_'+layer,d,binary=a.nexus)
 assert (m['picard_iterations']>1)==(layer=='snapshot')
 # Unit square and spatially constant fields: norm / sqrt(global dofs) is value.
 expected={'u':u,'v':v} if layer=='snapshot' else {'u':3,'v':1.5}
 for n,wanted in expected.items():
  f=m['systems'][n];assert abs(f['field_global_true_l2_norm']/(f['global_true_dofs']**.5)-wanted)<2e-8,(layer,n,f,wanted)
d=transferred(freq='per_step');d['solve']['mode']='steady'
m=run('fixed_boundary_no_cycle',d,binary=a.nexus);assert m['picard_iterations']==0
for n,wanted in {'u':3,'v':1.5}.items():
 f=m['systems'][n];assert abs(f['field_global_true_l2_norm']/(f['global_true_dofs']**.5)-wanted)<2e-8
# Two aliases consume one transfer with separate live Snapshot and Accepted planes.
d=base(('u','v'));d['modules']=['diffusion']
d['coefficients']=[{'name':'combined','type':'coupled_expression','expression':'0.5*live_value+0.5*accepted_value','dependencies':{
 'live_value':{'system':'u','input':'from_u','time_level':'snapshot'},'accepted_value':{'system':'u','input':'from_u','time_level':'accepted'}}}]
d['systems']=[{'name':'v','equation':{'fields':['v'],'kernels':[{'name':'mass','type':'mass','test_field':'v','trial_field':'v','coefficient':1},{'name':'source','type':'source','test_field':'v','coefficient':'combined'}]}},
 {'name':'u','equation':{'fields':['u'],'kernels':[{'name':'mass','type':'mass','test_field':'u','trial_field':'u','coefficient':1},{'name':'source','type':'source','test_field':'u','coefficient':10}]}}]
d['coupling']['transfers']=[{'source':'u','target':'v','source_field':'u','target_field':'v','input':'from_u','frequency':'per_iteration','method':'same_topology'}]
m=run('shared_transfer_planes',d,binary=a.nexus)
for n,wanted in {'u':10,'v':6}.items():
 f=m['systems'][n];assert abs(f['field_global_true_l2_norm']/f['global_true_dofs']**.5-wanted)<2e-8,(n,f,wanted)
run('unsupported_current_transfer',transferred('current'),error='Current derivatives',binary=a.nexus)
print('unified dependency schedule qualification passed')
