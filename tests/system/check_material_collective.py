#!/usr/bin/env python3
"""Real MPI-2 provider/staging/linear-solver failures through the application."""
import argparse,copy,json,math,pathlib,subprocess,tempfile
from case_tools import term
p=argparse.ArgumentParser()
for key in ('nexus','mpiexec','case','mesh','output'): p.add_argument('--'+key,required=True)
p.add_argument('--device',default='cpu'); a=p.parse_args()
root=pathlib.Path(a.output);root.mkdir(parents=True,exist_ok=True)
root=pathlib.Path(tempfile.mkdtemp(prefix='mpi-',dir=root));print('evidence_directory='+str(root),flush=True)
base=json.loads(pathlib.Path(a.case).read_text());base['meshes'][0]['file']=a.mesh
base['systems'][0].update(assembly='partial',source_unit='W/m3')
term(base['systems'][0],'source').setdefault('parameters',{})['source_value']=100.
base['time'].update(final=.2,max_steps=2)
def run(c,tag,code):
    cfg=root/(tag+'.json');cfg.write_text(json.dumps(c,indent=2));out=root/tag
    cmd=[a.mpiexec,'-n','2',a.nexus,str(cfg),'--device',a.device,'--device-policy','round_robin_shared','--output',str(out),'--metrics',str(out/'metrics.json')]
    r=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,timeout=90)
    (root/(tag+'.log')).write_text('COMMAND '+json.dumps(cmd)+'\nRETURN '+str(r.returncode)+'\n'+r.stdout+'\n'+r.stderr)
    assert r.returncode==code,(tag,r.returncode,r.stderr)
    m=json.loads((out/'metrics.json').read_text());h=m['systems']['heat']
    assert m['runtime']['mpi_size']==2 and m['device']==a.device and h['assembly']=='partial'
    assert h['material.material_pending']==0
    v=[]
    for field in sorted(out.glob('temperature.rank*.gf')):
        v.append([float(x) for x in field.read_text().split('Ordering: 0',1)[1].split()])
    assert len(v)==2
    return m,v,r.stderr
report={}
for kind in ('native-range','staging-range','linear-solver'):
    c=copy.deepcopy(base)
    if kind!='linear-solver':
        for index,mat in enumerate(c['materials']):
            mat['properties']['thermal_conductivity']=dict(
                provider=('material_library.linear_temperature' if kind=='native-range' else 'material_library.staged_linear_temperature'),
                unit='W/(m K)',execution=('device_native' if kind=='native-range' else 'host_staged'),
                parameters={key:dict(value=value,unit=unit) for key,value,unit in (
                    ('reference_value',3. if index==0 else .6,'W/(m K)'),('reference_temperature',300.,'K'),
                    ('temperature_coefficient',.001,'1/K'),('temperature_min',250.,'K'),('temperature_max',1000.,'K'))})
        if kind=='staging-range':
            for mat in c['materials']: mat['properties']['thermal_conductivity']['staging']='accepted_step'
        good=copy.deepcopy(c);good['time'].update(final=.1,max_steps=1)
        gm,gv,_=run(good,kind+'-accepted-reference',0)
        # Keep the accepted reference valid, then make only the fault fixture
        # invalid in the moderator region.  The accepted initial field is 350 K,
        # so 350.1 K remains valid during setup and exercises the range guard
        # deterministically after the first solve.
        c['materials'][1]['properties']['thermal_conductivity']['parameters']['temperature_max']['value']=350.1
        fm,fv,stderr=run(c,kind+'-fault',2)
        assert fm['time']['attempted_steps']==2 and fm['time']['accepted_steps']==1 and abs(fm['time']['time']-.1)<1e-14
        # The composite resource/observation lifecycle propagates rank-local
        # failure to every rank. Only rank 1 must carry the original cause.
        cause = ('Scalar material response failed value validation'
                 if kind == 'native-range' else 'Temperature above provider range')
        failures = [line for line in stderr.splitlines() if 'prepareStep failed' in line]
        assert any('[Rank 1]' in line and cause in line for line in failures), stderr
        assert all(cause not in line for line in failures if '[Rank 0]' in line), stderr
        assert 'transient step 1 rejected collectively' in stderr, stderr
        for g,f in zip(gv,fv):
            assert len(g)==len(f) and max(abs(x-y) for x,y in zip(g,f))<=1e-10
        for key in ('energy','material.material_conductivity_qdata_l2','material.material_state_revision'):
            assert abs(gm['systems']['heat'][key]-fm['systems']['heat'][key])<=1e-10,(kind,key)
        report[kind]=dict(attempted=2,accepted=1,accepted_field_preserved=True,pending=0)
    else:
        c['systems'][0]['solver'].update(max_iterations=1,relative_tolerance=1e-30,absolute_tolerance=1e-30)
        fm,fv,stderr=run(c,'linear-solver-fault',2)
        assert fm['time']['attempted_steps']==1 and fm['time']['accepted_steps']==0 and fm['time']['time']==0
        assert fm['systems']['heat']['solve_calls']==1
        for rank in fv: assert all(abs(x-350.)<=1e-10 for x in rank)
        # Constant properties acquire no temperature input. The pending
        # transaction must restore the empty store as well as the 350 K field.
        assert fm['systems']['heat']['material.material_state_revision']==0
        assert fm['systems']['heat']['material.material_state_generation']==1
        report[kind]=dict(attempted=1,accepted=0,accepted_field_preserved=True,pending=0)
(root/'report.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
