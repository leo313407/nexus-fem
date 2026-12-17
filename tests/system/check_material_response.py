#!/usr/bin/env python3
"""Independent external material/YAML contract qualification, no built-in physics."""
import argparse,copy,hashlib,json,pathlib,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--case',required=True);p.add_argument('--output',required=True);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);a=p.parse_args()
out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);original=yaml.safe_load(pathlib.Path(a.case).read_text());binary=pathlib.Path(a.binary).resolve();records=[]
def system(d):return d['systems'][0]
def states(d):return system(d)['material_state']
def prop(d):return d['materials'][0]['properties']['thermal_conductivity']
def frozen(d,level):
    for b in states(d).values():b.update(time_level=level,refresh='accepted' if level=='accepted' else 'subsolve')
    system(d)['parameters']['source']=0
def frozen_p(d,level):
    states(d)['pressure'].update(time_level=level,refresh='accepted' if level=='accepted' else 'subsolve');system(d)['parameters']['source']=-.432
def missing_derivative(d):prop(d)['parameters']['derivatives']={'value':0,'unit':'1'}
def unavailable_frozen(d):missing_derivative(d);frozen(d,'snapshot')
def current_outside(d):
    d['fields'].append(dict(d['fields'][1],name='external_pressure'));states(d)['pressure']['field']='external_pressure'
def cross_mesh(d):
    d['meshes'].append({'name':'other','nx':2,'ny':2});d['fields'].append(dict(d['fields'][1],name='foreign_pressure',mesh='other'));states(d)['pressure'].update(field='foreign_pressure',time_level='snapshot',refresh='subsolve')
def uniform(d):states(d)['pressure']={'value':2.8,'unit':'Pa'};system(d)['parameters']['source']=-.432
cases=[
 ('current',lambda d:None,None),
 ('temperature_only',lambda d:(prop(d)['parameters']['b'].update(value=0),system(d)['parameters'].update(source=-.4)),None),
 ('snapshot',lambda d:frozen(d,'snapshot'),None),('accepted',lambda d:frozen(d,'accepted'),None),
 ('snapshot_pressure',lambda d:frozen_p(d,'snapshot'),None),('accepted_pressure',lambda d:frozen_p(d,'accepted'),None),
 ('uniform_pressure',uniform,None),('explicit_freeze_without_derivative',unavailable_frozen,None),
 ('missing_derivative',missing_derivative,'requires analytic derivative'),
 ('missing_input',lambda d:states(d).pop('pressure'),'Missing material input'),
 ('unknown_input',lambda d:states(d).update(typo=copy.deepcopy(states(d)['pressure'])),'Unknown material input'),
 ('unknown_field',lambda d:states(d)['pressure'].update(field='absent'),'Unknown field'),
 ('wrong_unit',lambda d:states(d)['temperature'].update(unit='C'),'unit/component mismatch'),
 ('wrong_component',lambda d:states(d)['temperature'].update(component=1),'unit/component mismatch'),
 ('wrong_field_unit',lambda d:d['fields'][0].update(unit='C'),'Field unit mismatch'),
 ('wrong_quantity',lambda d:d['fields'][0].update(quantity='pressure'),'physical quantity mismatch'),
 ('wrong_space',lambda d:d['fields'][1].update(family='RT'),'space/component mismatch'),
 ('wrong_components',lambda d:d['fields'][1].update(components=2),'space/component mismatch'),
 ('current_outside_group',current_outside,'not a group unknown'),('cross_mesh',cross_mesh,'requires same-mesh reads'),
 ('wrong_port',lambda d:system(d)['bindings']['pressure'].update(field='T'),'quantity binding mismatch'),
 ('unknown_port',lambda d:system(d)['bindings'].update(typo=copy.deepcopy(system(d)['bindings']['pressure'])),'Unknown equation quantity binding'),
 ('wrong_refresh',lambda d:states(d)['pressure'].update(refresh='accepted'),'refresh conflicts'),
 ('unsupported_layer',lambda d:states(d)['pressure'].update(time_level='predictor'),'Unsupported scalar material state level')]
if a.device=='cpu' and a.ranks==1:cases.insert(1,('assembled_tangent',lambda d:system(d).setdefault('execution',{}).update(tangent='assembled'),None))
for name,change,error in cases:
    d=copy.deepcopy(original);change(d)
    if a.ranks>1:
        for m in d['meshes']:m['parallel']=True
    case=out/(name+'.yaml');case.write_text(yaml.safe_dump(d));dest=out/name
    cmd=([str(binary)] if a.ranks==1 else ['mpiexec','-n',str(a.ranks),str(binary)])+[str(case),'--device',a.device,'--device-policy','round_robin_shared','--no-vis','--no-file-vis','--output',str(dest),'--metrics','metrics.json']
    result=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180);(out/(name+'.log')).write_text(result.stdout)
    record={'name':name,'command':cmd,'returncode':result.returncode,'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest()}
    if error:assert result.returncode!=0 and error in result.stdout,(name,result.stdout)
    else:
        assert result.returncode==0,(name,result.stdout)
        metrics=json.loads((dest/'metrics.json').read_text());s=metrics['systems']['transport']
        for key in ['reference_temperature_error','reference_pressure_error']:assert s[key]<2e-8,(name,key,s[key])
        assert s['tangent_direction_relative_error']<1e-7,(name,s)
        quantities=metrics['quantities'];assert any(q['name']=='temperature' and q['unit']=='K' and q['role']=='output' for q in quantities)
        assert any(q['name']=='thermal_conductivity.temperature' and q['role']=='material_input' for q in quantities)
        record['errors']={k:s[k] for k in ['reference_temperature_error','reference_pressure_error','tangent_direction_relative_error']}
    records.append(record);(out/'summary.json').write_text(json.dumps(records,indent=2))
    print(name,'passed',flush=True)
inspect=([str(binary)] if a.ranks==1 else ['mpiexec','-n',str(a.ranks),str(binary)])+[str(out/'current.yaml'),'--inspect','--device',a.device,'--device-policy','round_robin_shared']
result=subprocess.run(inspect,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180);(out/'inspect.log').write_text(result.stdout)
assert result.returncode==0 and 'quantity_contracts=' in result.stdout and 'thermal_conductivity.temperature' in result.stdout and 'Pressure supplied to material' in result.stdout
print('external material contract passed')
