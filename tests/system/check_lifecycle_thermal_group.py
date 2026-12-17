#!/usr/bin/env python3
"""Existing thermal lifecycle/diagnostics in a real mixed-order group."""
import argparse,copy,json,pathlib,subprocess,uuid,yaml
p=argparse.ArgumentParser();p.add_argument('--nexus',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
out=pathlib.Path(a.output).resolve()/uuid.uuid4().hex;out.mkdir(parents=True);rows=[]
base={'case_version':3,'runtime':{'device':a.device},'modules':['thermal'],
 'meshes':[{'name':'mesh','nx':4,'ny':4,'parallel':True}], 'fields':[], 'coefficients':[], 'systems':[],
 'solve':{'mode':'transient','groups':[{'name':'coupled','equations':['left','right']}]},
 'time':{'initial':0,'final':.01,'dt':.001,'max_steps':20},'visualization':{'enabled':False},'output':{'metrics':'metrics.json'}}
for name,field,order,diffusivity in [('left','T1',1,.1),('right','T2',2,.2)]:
 initial='initial_'+name
 base['coefficients'].append({'name':initial,'type':'expression','expression':'sin(pi*x)*sin(pi*y)'})
 base['fields'].append({'name':field,'mesh':'mesh','family':'H1','order':order,'quantity':'temperature','unit':'K','initial_function':initial})
 def role(kind,parameters=None):
  return {'name':kind,'type':'thermal.energy.'+kind,'test_field':field,'parameters':parameters or {},
          'bindings':{'temperature':{'field':field,'unit':'K','time_level':'current'}}}
 base['systems'].append({'name':name,'type':'transient_composed','execution':{'bdf_order':1},
  'solver':{'relative_tolerance':1e-12,'absolute_tolerance':1e-14,'max_iterations':1000},
  'equation':{'fields':[field], 'kernels':[role('storage'),role('diffusion',{'diffusivity':diffusivity}),role('source')],
   'boundary_conditions':[{'name':'wall','type':'dirichlet','field':field,'value':0.,'unit':'K'}],
   'observables':[dict(role('integral'),name='energy'),{'name':'temperature','type':'bounds','test_field':field},
                  {'name':'balance','type':'equation_balance','test_field':field}]}})
def run(d,tag,expected_steps=10):
 dest=out/tag;d=copy.deepcopy(d);d['output']['directory']=str(dest);f=out/(tag+'.yaml');f.write_text(yaml.safe_dump(d))
 cmd=(['mpiexec','-n',str(a.ranks)] if a.ranks>1 else [])+[a.nexus,str(f),'--device',a.device,'--device-policy','round_robin_shared','--no-vis','--no-file-vis']
 r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120);(out/(tag+'.log')).write_text(r.stdout);assert r.returncode==0,(tag,r.stdout)
 m=json.loads((dest/'metrics.json').read_text());assert m['time']['accepted_steps']==expected_steps;rows.append({'name':tag,'command':cmd,'returncode':r.returncode});return m
for material in [False,True]:
 d=copy.deepcopy(base)
 if material:
  d['materials']=[];d['material_maps']=[]
  for i,s in enumerate(d['systems']):
   s.update(material_map='map'+str(i),source_unit='W/m3')
   s['equation']['kernels'][1]['parameters']={}
   s['equation']['kernels'][2]['parameters']={'source_value':100*(i+1)}
   d['fields'][i].pop('initial_function')
   s['equation']['boundary_conditions'][0].update(value=300+100*i,unit='K');d['fields'][i].update(initial_value=300+100*i)
   name='mat'+str(i);d['materials'].append({'name':name,'id':name,'model':'RegressionFuel','properties':{'mass_density':{'provider':'material_library.constant','unit':'kg/m3','value':1},'specific_heat_capacity':{'provider':'material_library.constant','unit':'J/(kg K)','value':1},'thermal_conductivity':{'provider':'material_library.constant','unit':'W/(m K)','value':.1*(i+1)}}})
   d['material_maps'].append({'name':'map'+str(i),'mesh':'mesh','assignments':[{'material':name,'attributes':[1]}]})
 tag='material' if material else 'mms';group=run(d,tag+'-group');d['solve'].pop('groups');partition=run(d,tag+'-partition')
 for member in ['left','right']:
  g=group['systems']['coupled'];s=partition['systems'][member]
  for key in ['energy','temperature.min','temperature.max','balance.residual_normalized']:
   assert abs(g[member+'.'+key]-s[key])<1e-8,(tag,member,key,g[member+'.'+key],s[key])
  assert g[member+'.balance.residual_normalized']<1e-8,(tag,member,g)
# Loading a checkpoint republishes the restored field without creating a new
# accepted event. Check both a no-step restore and continuation, for a group
# and separate equations; merely comparing final field values misses this bug.
for grouped in [True,False]:
 d=copy.deepcopy(base)
 if not grouped:d['solve'].pop('groups')
 for system in d['systems']:
  field=system['equation']['fields'][0]
  for event in ['accepted','before_step','after_step']:
   system['equation']['observables'].append({'name':event+'_mean','type':'mean','test_field':field,
    'parameters':{'execute_on':event,'initial':event!='accepted','every':1}})
 tag='restart-group' if grouped else 'restart-partition'
 full=run(d,tag+'-full')
 seed=copy.deepcopy(d);seed['time'].update(final=.005,checkpoint_interval=5,checkpoint_directory=str(out/(tag+'-checkpoint')))
 saved=run(seed,tag+'-seed',5)
 restore=copy.deepcopy(d);restore['time'].update(final=.005,restart_from=seed['time']['checkpoint_directory'])
 loaded=run(restore,tag+'-no-step',5)
 restore['time']['final']=.01
 continued=run(restore,tag+'-continued')
 for reference,actual,label in [(saved,loaded,'no-step'),(full,continued,'continued')]:
  for system,values in reference['systems'].items():
   for key,value in values.items():
    if key.endswith('_mean') or ('observations.' in key and key.endswith('_mean.evaluations')):
     assert abs(actual['systems'][system][key]-value)<1e-12,(tag,label,system,key,value,actual['systems'][system][key])
(out/'summary.json').write_text(json.dumps(rows,indent=2));print('thermal lifecycle grouped/partitioned and restart observation qualification passed',out)
