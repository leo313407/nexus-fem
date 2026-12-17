from case_tools import term
#!/usr/bin/env python3
"""Input, registration and template cases; actual application exit/log evidence."""
import argparse,copy,json,pathlib,subprocess,tempfile
p=argparse.ArgumentParser()
for k in ('nexus','case','mesh','output'):p.add_argument('--'+k,required=True)
a=p.parse_args();root=pathlib.Path(a.output);root.mkdir(parents=True,exist_ok=True)
root=pathlib.Path(tempfile.mkdtemp(prefix='config-',dir=root));print('evidence_directory='+str(root),flush=True)
base=json.loads(pathlib.Path(a.case).read_text());base['meshes'][0]['file']=a.mesh
base['time'].update(final=.1,max_steps=1)
def conduct(c):return c['materials'][0]['properties']['thermal_conductivity']
def state(c):return c['systems'][0]['material_state']['temperature']
def linear(c):
    c['materials'][0]['properties']['thermal_conductivity']=dict(provider='material_library.linear_temperature',unit='W/(m K)',parameters={k:dict(value=v,unit=u) for k,v,u in [('reference_value',3.,'W/(m K)'),('reference_temperature',300.,'K'),('temperature_coefficient',.001,'1/K'),('temperature_min',250.,'K'),('temperature_max',1000.,'K')]})
report={}
def run(c,tag,success=False,inspect=False):
    cfg=root/(tag+'.json');cfg.write_text(json.dumps(c,indent=2));out=root/tag
    cmd=[a.nexus,str(cfg),'--device','cpu','--output',str(out),'--metrics',str(out/'metrics.json')]+(['--inspect'] if inspect else [])
    r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=30)
    (root/(tag+'.log')).write_text('COMMAND '+json.dumps(cmd)+'\nRETURN '+str(r.returncode)+'\n'+r.stdout+'\n'+r.stderr)
    assert r.returncode==(0 if success else 1),(tag,r.returncode,r.stderr)
    if not success:assert '[Fatal]' in r.stderr,(tag,'missing diagnostic')
    report[tag]=dict(exit=r.returncode,diagnostic=r.stderr.strip())
    return out,r.stdout
cases=[
 ('empty-id',lambda c:c['materials'][0].update(id='')),
 ('empty-name',lambda c:c['materials'][0].update(name='')),
 ('duplicate-id',lambda c:c['materials'][1].update(id=c['materials'][0]['id'])),
 ('duplicate-name',lambda c:c['materials'][1].update(name=c['materials'][0]['name'])),
 ('unknown-model',lambda c:c['materials'][0].update(model='unknown')),
 ('unknown-provider',lambda c:conduct(c).update(provider='other.constant')),
 ('unknown-provider-version',lambda c:conduct(c).update(provider_version='2')),
 ('unknown-property',lambda c:c['materials'][0]['properties'].update(unknown=copy.deepcopy(conduct(c)))),
 ('unknown-state',lambda c:c['systems'][0]['material_state'].update(unknown=dict(value=1.,unit='1'))),
 ('missing-unit',lambda c:conduct(c).pop('unit')),
 ('wrong-unit',lambda c:conduct(c).update(unit='cm')),
 ('missing-value',lambda c:conduct(c).pop('value')),
 ('nonfinite-value',lambda c:conduct(c).update(value='.nan')),
 ('zero-property',lambda c:conduct(c).update(value=0.)),
 ('negative-property',lambda c:conduct(c).update(value=-1.)),
 ('tensor-request',lambda c:conduct(c).update(rank=2)),
 ('face-request',lambda c:conduct(c).update(location='face')),
 ('region-request',lambda c:conduct(c).update(location='region_average')),
 ('duplicate-attribute',lambda c:c['material_maps'][0]['assignments'][0].update(attributes=[1,1])),
 ('absent-attribute',lambda c:c['material_maps'][0]['assignments'][0].update(attributes=[1,99])),
 ('zero-attribute',lambda c:c['material_maps'][0]['assignments'][0].update(attributes=[0,1])),
 ('boundary-only-attribute',lambda c:c['material_maps'][0]['assignments'][0].update(attributes=[1,3])),
 ('uncovered-map',lambda c:c['material_maps'][0]['assignments'].pop()),
 ('map-unknown-material',lambda c:c['material_maps'][0]['assignments'][0].update(material='unknown')),
 ('map-unknown-mesh',lambda c:c['material_maps'][0].update(mesh='unknown')),
 ('legacy-diffusivity',lambda c:c['systems'][0].update(diffusivity=2.)),
 ('legacy-capacity',lambda c:c['systems'][0].update(capacity_coefficient='old')),
 ('legacy-source',lambda c:c['systems'][0].update(source_coefficient='old')),
 ('automatic-source',lambda c:c['systems'][0].update(heat_source_system='heat')),
 ('missing-source-unit',lambda c:term(c['systems'][0],'source').setdefault('parameters',{}).update(source_value=1.)),
 ('wrong-source-unit',lambda c:(term(c['systems'][0],'source').setdefault('parameters',{}).update(source_value=1.),c['systems'][0].update(source_unit='W/m2'))),
 ('nonfinite-state',lambda c:c['systems'][0]['material_state'].update(temperature=dict(value='.inf',unit='K'))),
 ('advection',lambda c:c['systems'][0].update(advection_velocity=[1.,0.])),
 ('supg',lambda c:c['systems'][0].update(stabilization='supg')),
 ('host-only-pa',lambda c:conduct(c).update(execution='host_only')),
 ('native-staging',lambda c:conduct(c).update(execution='device_native',staging='setup')),
 ('unknown-execution',lambda c:conduct(c).update(execution='fallback')),
 ('unknown-staging',lambda c:conduct(c).update(staging='every_point')),
 ('wrong-state-unit',lambda c:state(c).update(unit='degC')),
 ('predictor-state',lambda c:state(c).update(time_level='predictor')),
 ('nonlinear-state',lambda c:state(c).update(time_level='current_nonlinear')),
 ('two-state-sources',lambda c:state(c).update(value=300.)),
 ('no-state-source',lambda c:state(c).pop('field')),
 ('unknown-state-field',lambda c:state(c).update(field='unknown')),
 ('unknown-state-option',lambda c:state(c).update(typo=True)),
 ('unknown-coupling-buffer',lambda c:c['systems'][0]['material_state'].update(temperature=dict(coupling='unknown',unit='K'))),
 ('invalid-valid-range',lambda c:conduct(c).update(valid_range=[5.,1.])),
 ('outside-valid-range',lambda c:conduct(c).update(valid_range=[.1,1.])),
]
for tag,change in cases:
    c=copy.deepcopy(base);change(c);run(c,tag)
for tag,change in [
 ('missing-state-binding',lambda c:c['systems'][0].pop('material_state')),
 ('wrong-parameter-unit',lambda c:conduct(c)['parameters']['reference_value'].update(unit='K')),
 ('missing-parameter-unit',lambda c:conduct(c)['parameters']['reference_value'].pop('unit')),
 ('correlation-range',lambda c:conduct(c)['parameters']['temperature_max'].update(value=300.)),
 ('bad-parameter-range',lambda c:conduct(c)['parameters']['temperature_min'].update(value=1001.)),
 ('native-accepted-staging',lambda c:conduct(c).update(staging='accepted_step')),
]:
    c=copy.deepcopy(base);linear(c);change(c);run(c,tag)
for property_name in ('mass_density','specific_heat_capacity'):
    c=copy.deepcopy(base);linear(c)
    c['materials'][0]['properties'][property_name]=copy.deepcopy(conduct(c))
    c['materials'][0]['properties'][property_name]['unit']='kg/m3' if property_name=='mass_density' else 'J/(kg K)'
    c['materials'][0]['properties'][property_name]['parameters']['reference_value']['unit']=c['materials'][0]['properties'][property_name]['unit']
    # Accepted-state density and heat capacity use the same property contract
    # as conductivity; the preserved pre-refactor binary also accepts these.
    run(c,'dependent-'+property_name,True)
c=copy.deepcopy(base)
for f in c['fields']:f.update(quantity='temperature',unit='K')
run(c,'typed-field-state',True)
c=copy.deepcopy(base)
for m in c['materials']:m.pop('properties')
c['systems'][0].pop('material_state')
out,_=run(c,'template-defaults-no-state',True)
q=[float(x) for x in (out/'heat.conductivity.rank000000.qdata').read_text().split()]
assert q==[3.]*4+[.6]*4
c['materials'][1]['phase']='liquid';run(c,'static-liquid-label',True)
out,text=run(c,'inspect-expanded-template',True,True)
assert all(s in text for s in ('data_hash=','execution=','global_coverage=validated','material_fingerprint=','properties=3'))
c=copy.deepcopy(base);linear(c);c['systems'][0]['material_state']['temperature']=dict(value=350.,unit='K',time_level='accepted')
out,_=run(c,'uniform-state',True)
q=[float(x) for x in (out/'heat.conductivity.rank000000.qdata').read_text().split()]
assert max(abs(x-3.15) for x in q[:4])<=1e-12
# An explicit existing coupling id supplies an accepted snapshot, never a trial buffer.
c=copy.deepcopy(base);linear(c)
c['fields'].append(dict(name='donor_temperature',mesh='core',family='H1',order=1,initial_value=350.,quantity='temperature',unit='K'))
donor=copy.deepcopy(c['systems'][0]);donor.update(name='donor',material_map='')
term(donor,'source').setdefault('parameters',{})['source_value']=100.
for k in donor['equation']['kernels']+donor['equation']['observables']:
 if k.get('test_field')=='temperature':k['test_field']='donor_temperature'
 if 'fields' in k:k['fields']=['donor_temperature']
 for b in k.get('bindings',{}).values():
  if b.get('field')=='temperature':b['field']='donor_temperature'
donor.pop('material_state');donor['equation']['fields']=['donor_temperature']
c['systems'].insert(0,donor)
c['systems'][1]['material_state']['temperature']=dict(coupling='donor',source='material_temperature',unit='K',time_level='accepted')
c['coupling']=dict(scheme='staggered_once',transfers=[dict(source='donor',target='heat',source_field='donor_temperature',target_field='temperature',purpose='material_temperature',frequency='per_step',method='same_topology')])
c['time'].update(final=.2,max_steps=2)
out,_=run(c,'accepted-coupling-buffer',True)
# Multiple execution systems use the member output directory (batch four).
q=[float(x) for x in (out/'heat'/'heat.conductivity.rank000000.qdata').read_text().split()]
assert max(abs(x-3.18) for x in q[:4])<=1e-12,q
(root/'report.json').write_text(json.dumps(report,indent=2));print('config_cases_passed='+str(len(report)))
