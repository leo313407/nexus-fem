#!/usr/bin/env python3
"""Independent Q1/two-layer energy and three-mode restart acceptance.
Only Python stdlib; generated JSON is a YAML subset. All outputs are invocation-local.
"""
import argparse, copy, json, math, pathlib, subprocess, tempfile
from case_tools import load_case, term

p = argparse.ArgumentParser()
p.add_argument('--nexus', required=True)
p.add_argument('--mesh', required=True)
p.add_argument('--output', required=True)
p.add_argument('--device', default='cpu')
p.add_argument('--assembly', default='full')
a = p.parse_args()
root = pathlib.Path(a.output); root.mkdir(parents=True, exist_ok=True)
root = pathlib.Path(tempfile.mkdtemp(prefix='acceptance-', dir=root))
print('evidence_directory='+str(root), flush=True)

def prop(value, unit):
    return dict(provider='material_library.constant', unit=unit, value=value, execution='device_native')

def base(mode='constant'):
    materials = []
    for name, rho, cp, k in [('fuel', 2., 3., 3.), ('moderator', 2., 5., .6)]:
        properties = dict(mass_density=prop(rho, 'kg/m3'),
                          specific_heat_capacity=prop(cp, 'J/(kg K)'),
                          thermal_conductivity=prop(k, 'W/(m K)'))
        if mode != 'constant' and name == 'fuel':
            properties['thermal_conductivity'] = dict(
                provider=('material_library.linear_temperature' if mode == 'native' else 'material_library.staged_linear_temperature'),
                unit='W/(m K)', execution=('device_native' if mode == 'native' else 'host_staged'),
                parameters={
                    'reference_value':dict(value=3.,unit='W/(m K)'),
                    'reference_temperature':dict(value=300.,unit='K'),
                    'temperature_coefficient':dict(value=.001,unit='1/K'),
                    'temperature_min':dict(value=250.,unit='K'),
                    'temperature_max':dict(value=1000.,unit='K')})
        if mode == 'staged' and name == 'fuel': properties['thermal_conductivity']['staging']='accepted_step'
        materials.append(dict(id=name,name=name,model=('RegressionFuel' if name=='fuel' else 'RegressionModerator'),phase='solid',properties=properties))
    case = load_case(pathlib.Path(__file__).parent / 'cases/material-energy.json')
    case['runtime'] = {'device': a.device}
    case['meshes'][0]['file'] = str(pathlib.Path(a.mesh).resolve())
    case['materials'] = materials
    system = case['systems'][0]
    system['assembly'] = a.assembly
    case['time'].update(final=.3, max_steps=3)
    return case

qdata_by_tag={}
def run(cfg, tag, expected=0, diagnostic=None):
    path=root/(tag+'.json'); path.write_text(json.dumps(cfg, indent=2))
    out=root/tag
    command=[a.nexus,str(path),'--device',a.device,'--output',str(out),'--metrics',str(out/'metrics.json')]
    result=subprocess.run(command,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=90)
    (root/(tag+'.log')).write_text('COMMAND '+json.dumps(command)+'\nRETURN '+str(result.returncode)+'\n'+result.stdout+'\n'+result.stderr)
    assert result.returncode==expected, (tag,result.returncode,result.stderr)
    if diagnostic: assert diagnostic in result.stderr, (tag,'wrong rejection layer',result.stderr)
    if expected: return None
    metrics=json.loads((out/'metrics.json').read_text())
    assert metrics['systems']['heat']['assembly']==a.assembly, (tag,'actual assembly mismatch')
    assert metrics['device']==a.device
    values=[float(x) for x in (out/'temperature.rank000000.gf').read_text().split('Ordering: 0',1)[1].split()]
    assert len(values)==6 and all(map(math.isfinite,values))
    qdata_by_tag[tag]=[float(x) for x in (out/'heat.conductivity.rank000000.qdata').read_text().split()]
    assert all(map(math.isfinite,qdata_by_tag[tag]))
    return metrics,values

# Exact integration of bilinear Q1 fields, unit thickness. Vertex ordering follows
# the checked-in two-layer mesh. No fixed-temperature boundary hides a reaction.
elements=[(.4,6.,(0,1,4,3)),(.6,10.,(1,2,5,4))]
def energy(v): return sum(area*C*sum(v[i] for i in ids)/4 for area,C,ids in elements)
def l2_squared(v):
    # Exact tensor-product Gauss integration (two points) of Q1 squared.
    result=0.
    for area,C,ids in elements:
        u=[v[i] for i in ids]
        for x in ((1-1/math.sqrt(3))/2,(1+1/math.sqrt(3))/2):
            for y in ((1-1/math.sqrt(3))/2,(1+1/math.sqrt(3))/2):
                value=(1-x)*(1-y)*u[0]+x*(1-y)*u[1]+x*y*u[2]+(1-x)*y*u[3]
                result+=area*.25*value*value
    return result
report={'device':a.device,'assembly':a.assembly,'energy':{},'restart':{}}
for mode in ('adiabatic','multi-input','robin'):
    c=base(); s=c['systems'][0]
    if mode!='adiabatic':
        term(s,'source').setdefault('parameters',{})['source_value']=7.
        s['source_unit']='W/m3'
    if mode=='multi-input':
        s['equation']['boundary_conditions']=[dict(type='neumann',attributes=[1],value=2.,unit='W/m2'),dict(type='neumann',attributes=[2],value=3.,unit='W/m2')]
    if mode=='robin':
        s['equation']['boundary_conditions']=[dict(type='robin',attributes=[1],h=2.,exterior_value=300.,unit='W/(m2 K)',exterior_unit='K'),dict(type='robin',attributes=[2],h=4.,exterior_value=400.,unit='W/(m2 K)',exterior_unit='K')]
    for i,b in enumerate(s['equation']['boundary_conditions']):b['name']='boundary_'+str(i);b['field']='temperature'
    cumulative=0.; worst=0.
    for step in (1,2,3):
        c['time'].update(final=.1*step,max_steps=step)
        m,v=run(c,mode+'-'+str(step)); h=m['systems']['heat']
        power=0. if mode=='adiabatic' else 12.
        if mode=='robin': power=7.+2.*(300.-(v[0]+v[3])/2)+4.*(400.-(v[2]+v[5])/2)
        cumulative+=.1*power
        delta=energy(v)-2940.
        residual=abs(delta-cumulative)/max(1.,abs(delta),abs(cumulative))
        if mode == 'adiabatic': assert abs(delta) <= 1e-10, (mode, step, delta)
        assert residual<=1e-8,(mode,step,delta,cumulative,residual)
        assert abs(h['energy']-energy(v))<=1e-12*max(1.,abs(energy(v)))
        assert h['balance.residual_normalized']<=1e-8
        assert m['time']['accepted_steps']==step
        worst=max(worst,residual)
    report['energy'][mode]=dict(steps=3,max_cumulative_residual=worst,unit='J per unit out-of-plane thickness',Tref_K=0.)

final_fields={}
for mode in ('constant','native','staged'):
    c=base(mode); c['systems'][0]['equation']['boundary_conditions']=[dict(type='dirichlet',attributes=[1],value=400.,unit='K'),dict(type='dirichlet',attributes=[2],value=300.,unit='K')]
    for i,b in enumerate(c['systems'][0]['equation']['boundary_conditions']):b.update(name='boundary_'+str(i),field='temperature')
    cont={}
    for steps in (2,3):
        cc=copy.deepcopy(c); cc['time'].update(final=.1*steps,max_steps=steps)
        cont[steps]=run(cc,mode+'-continuous-'+str(steps))
    seed=copy.deepcopy(c); cp=root/(mode+'-checkpoint')
    seed['time'].update(final=.1,max_steps=1,checkpoint_interval=1,checkpoint_directory=str(cp))
    seed_result=run(seed,mode+'-seed')
    cont[1]=seed_result
    gen=(cp/'latest').read_text().strip(); manifest=cp/gen/'manifest.txt'
    original=manifest.read_text()
    for steps in (2,3):
        restart=copy.deepcopy(c); restart['time'].update(final=.1*steps,max_steps=steps,restart_from=str(cp))
        rm,rv=run(restart,mode+'-restart-'+str(steps)); cm,cv=cont[steps]
        err=math.sqrt(l2_squared([x-y for x,y in zip(cv,rv)])/max(1.,l2_squared(cv)))
        assert err<=1e-8,(mode,'field L2 mismatch',err)
        assert rm['time']['accepted_steps']==cm['time']['accepted_steps']==steps
        rh,ch=rm['systems']['heat'],cm['systems']['heat']
        for key in ('energy','material.material_conductivity_qdata_l2'):
            assert abs(rh[key]-ch[key])<=1e-12*max(1.,abs(ch[key])),(mode,key,rh[key],ch[key])
        assert rh['material.material_state_generation']>ch['material.material_state_generation']
        assert rh['material.material_restart_rebuild_count']==1
        assert rh['material.material_conductivity.qdata_cache_misses']>=2
        assert rh['material.material_pending']==0
        qref=qdata_by_tag[mode+'-continuous-'+str(steps)]
        qrest=qdata_by_tag[mode+'-restart-'+str(steps)]
        assert len(qref)==len(qrest) and max(abs(x-y) for x,y in zip(qref,qrest))<=1e-12*max(map(abs,qref)),(mode,'pointwise qdata mismatch')
        # Accepted-step lag: the final operator consumed the previous accepted field.
        previous=cont[steps-1][1]
        expected=[]
        for e,(_,_,ids) in enumerate(elements):
            for eta in ((1-1/math.sqrt(3))/2,(1+1/math.sqrt(3))/2):
                for xi in ((1-1/math.sqrt(3))/2,(1+1/math.sqrt(3))/2):
                    t=sum(w*previous[i] for w,i in zip(((1-xi)*(1-eta),xi*(1-eta),xi*eta,(1-xi)*eta),ids))
                    expected.append((3.*(1+.001*(t-300.)) if mode!='constant' else 3.) if e==0 else .6)
        assert len(qref)==len(expected) and max(abs(x-y) for x,y in zip(qref,expected))<=1e-12*max(expected),(mode,'independent lagged property formula')
        report['restart'][mode+'-'+str(steps)]=dict(relative_L2=err,generation=rh['material.material_state_generation'],qdata_rebuilds=rh['material.material_restart_rebuild_count'])
    # Restart from a checkpoint produced by an already restored process.
    cp2=root/(mode+'-checkpoint-generation2')
    second=copy.deepcopy(c);second['time'].update(final=.2,max_steps=2,restart_from=str(cp),checkpoint_interval=1,checkpoint_directory=str(cp2))
    sm,sv=run(second,mode+'-generation2-seed')
    third=copy.deepcopy(c);third['time'].update(final=.3,max_steps=3,restart_from=str(cp2))
    tm,tv=run(third,mode+'-generation3-restart')
    assert tm['systems']['heat']['material.material_state_generation']>sm['systems']['heat']['material.material_state_generation']
    assert math.sqrt(l2_squared([x-y for x,y in zip(tv,cont[3][1])])/l2_squared(cont[3][1]))<=1e-8
    assert max(abs(x-y) for x,y in zip(qdata_by_tag[mode+'-generation3-restart'],qdata_by_tag[mode+'-continuous-3']))<=1e-12
    report['restart'][mode+'-multigeneration']=dict(generation=tm['systems']['heat']['material.material_state_generation'],accepted=tm['time']['accepted_steps'])
    final_fields[mode]=cont[3][1]
    if mode=='native':
        restart=copy.deepcopy(c); restart['time'].update(restart_from=str(cp))
        bad=copy.deepcopy(restart); bad['materials'][0]['properties']['thermal_conductivity']['parameters']['reference_value']['value']=3.1
        run(bad,'reject-physics',1,'Checkpoint case fingerprint mismatch')
        bad=copy.deepcopy(restart); b=bad['materials'][0]['properties']['thermal_conductivity']; b.update(provider='material_library.staged_linear_temperature',execution='host_staged')
        run(bad,'reject-staging',1,'Checkpoint case fingerprint mismatch')
        for key in ('property.thermal_conductivity@1','state_time_level.temperature'):
            lines=original.splitlines(); found=False
            for i,line in enumerate(lines):
                if line.startswith('system_metadata heat '+key+' '):
                    lines[i]='system_metadata heat '+key+' "intentionally-incompatible"'; found=True
            assert found,key
            manifest.write_text('\n'.join(lines)+'\n')
            run(restart,'reject-'+key,1,'Checkpoint system metadata mismatch')
            manifest.write_text(original)
        bad=copy.deepcopy(restart); bad['systems'][0]['material_state']['temperature']['time_level']='predictor'
        run(bad,'reject-input-time-level',1,'requires accepted temperature state')
        bad=copy.deepcopy(restart); bad['materials'][0]['properties']['thermal_conductivity']['unit']='cm'
        run(bad,'reject-input-unit',1,'SI unit')
        equivalent=copy.deepcopy(restart); equivalent['materials'][0]['properties']['thermal_conductivity']['unit']='W/(m*K)'
        run(equivalent,'restart-equivalent-unit')
err=math.sqrt(l2_squared([x-y for x,y in zip(final_fields['native'],final_fields['staged'])])/max(1.,l2_squared(final_fields['native'])))
assert err<=1e-8
report['native_staged_relative_L2']=err
(root/'report.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
