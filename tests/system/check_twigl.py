#!/usr/bin/env python3
"""TWIGL: independent published power samples, eigenvalue, delayed state,
restart and optional refinement/backend qualification. Python standard library.
"""
import argparse,csv,json,math,pathlib,subprocess,uuid
from case_tools import load_case
p=argparse.ArgumentParser()
p.add_argument('--nexus',required=True);p.add_argument('--source',required=True);p.add_argument('--output',required=True)
p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--mpiexec',default='mpiexec')
p.add_argument('--qualification',action='store_true');a=p.parse_args()
root=pathlib.Path(a.output).resolve();root.mkdir(parents=True,exist_ok=True)
source=pathlib.Path(a.source).resolve()/'examples/neutronics/twigl'
report={}
def run(kind,tag,refinement=0,dt=.005,final=.5,checkpoint=None,restart=None,perturbation=None):
    case_data=load_case(source/(kind+'.yaml'))
    if perturbation == 'none':
        absorption=next(k for k in case_data['systems'][0]['equation']['kernels'] if k['name']=='absorption_thermal')
        absorption['parameters']={'values':[.15,.15,.05]}
        for observable in case_data['systems'][0]['equation']['observables']:
            if observable['name'] in ('thermal_absorption_region_1','cross_section_time'):
                observable['parameters']['regional_time']='0.15;0.15;0.05'
    if kind!='critical':
        time=dict(initial=0.,final=final,dt=dt,max_steps=10000)
        if checkpoint:time.update(checkpoint_interval=1,checkpoint_directory=str(checkpoint))
        if restart:time.update(restart_from=str(restart))
        case_data['time']=time
    case=root/(tag+'.json');case.write_text(json.dumps(case_data));out=root/tag
    cmd=[a.nexus,str(case),'--device',a.device,'--refine',str(refinement),'--output',str(out),'--metrics','metrics.json']
    if a.ranks>1:
        if a.device=='cuda':cmd+=['--device-policy','round_robin_shared']
        cmd=[a.mpiexec,'-n',str(a.ranks)]+cmd
    r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=600)
    (root/(tag+'.log')).write_text('COMMAND '+json.dumps(cmd)+'\n'+r.stdout)
    assert r.returncode==0,(tag,r.returncode,r.stdout[-4000:])
    m=json.loads((out/'metrics.json').read_text());s=m['systems']['twigl'];assert s['platform_equation_plan']==1
    assert math.isfinite(s['final_norm'])
    if kind=='critical':
        assert abs(s['k_effective']-.91320)*1e5<20,(tag,s['k_effective'])
        assert s['eigen_residual']<1e-7
        report[tag]=dict(k=s['k_effective'],residual=s['eigen_residual'],seconds=m['total_seconds']);return s
    rows=list(csv.DictReader((out/'twigl-history.csv').open()))
    for row in rows:
        assert all(math.isfinite(float(x)) for x in row.values())
        assert all(float(row[k])>0 for k in ('power','fast_integral','thermal_integral','precursor_integral'))
    assert s['compiled_field_blocks']==3
    assert abs(s['initial_eigenvalue']-.91320)*1e5<20
    # This is a host-side observation after PA projection on CUDA. A stale
    # host coefficient must not pass solely because power samples agree.
    expected_absorption = .15 if perturbation == 'none' else .15*(
        .97666 if kind == 'step' or final > .2 else 1.-.11667*final)
    assert abs(s['thermal_absorption_region_1']-expected_absorption)<1e-12,(tag,s['thermal_absorption_region_1'],expected_absorption)
    assert abs(s['cross_section_time']-final)<1e-12
    if kind=='step' and final==.5 and dt==.005 and not restart:
        assert s['operator_cache_builds']<=3 and s['operator_cache_hits']>=97,(tag,s['operator_cache_builds'],s['operator_cache_hits'])
    result={round(float(row['time']),10):float(row['power']) for row in rows}
    report[tag]=dict(power=result,final_integrals={k:float(rows[-1][k]) for k in ('fast_integral','thermal_integral','precursor_integral')},seconds=m['total_seconds'],final_residual=s['block_residual_norm'])
    return result
# Tables 17/18, POLCA-T reference: SP-MI-17-96D3-A. Rounded values
# are compared with 0.5% tolerance, not treated as high-precision exact data.
reference={'step':{.1:2.061,.2:2.080,.3:2.097,.4:2.114,.5:2.132},
           'ramp':{.1:1.308,.2:1.961,.3:2.076,.4:2.093,.5:2.111}}
run('critical','critical-h2')
for kind in ('step','ramp'):
    values=run(kind,kind)
    for t,power in reference[kind].items():assert abs(values[t]/power-1)<.005,(kind,t,values[t],power)
# No perturbation must preserve the initialized three-field equilibrium.
none=run('step','stationary',final=.025,perturbation='none')
assert max(abs(x-1) for x in none.values())<1e-7
# All fields, including precursor history, participate in the same transaction.
continuous=run('step','continuous',final=.05)
checkpoint=root/('checkpoint-'+uuid.uuid4().hex)
run('step','seed',final=.025,checkpoint=checkpoint)
restarted=run('step','restart',final=.05,restart=checkpoint)
assert abs(continuous[.05]/restarted[.05]-1)<1e-9
for key in ('fast_integral','thermal_integral','precursor_integral'):
    assert abs(report['continuous']['final_integrals'][key]/report['restart']['final_integrals'][key]-1)<1e-9
if a.qualification:
    run('critical','critical-h1',refinement=1)
    for kind in ('step','ramp'):
        coarse=report[kind]['power'][.5]
        fine=run(kind,kind+'-dt-half',dt=.0025)
        space=run(kind,kind+'-h1',refinement=1)
        assert abs(fine[.5]/coarse-1)<.002,(kind,'time refinement',coarse,fine[.5])
        assert abs(space[.5]/coarse-1)<.002,(kind,'space refinement',coarse,space[.5])
(root/'qualification.json').write_text(json.dumps(report,indent=2));print('TWIGL accepted:',root)
