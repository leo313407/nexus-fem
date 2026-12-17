#!/usr/bin/env python3
"""External paired exchange: analytic BDF balance, Celsius, frozen material, partition."""
import argparse, copy, hashlib, json, pathlib, subprocess, yaml
p=argparse.ArgumentParser()
for key in ('binary','output'): p.add_argument('--'+key,required=True)
p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1)
a=p.parse_args();root=pathlib.Path(__file__).resolve().parents[2]
out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True)
base=yaml.safe_load((root/'tests/sdk/advanced/exchange.yaml').read_text())
base['meshes'][0]['parallel']=a.ranks>1;records=[]
def run(name,c,expected,extra=()):
    file=out/(name+'.yaml');file.write_text(yaml.safe_dump(c,sort_keys=False))
    cmd=([ '/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)] if a.ranks>1 else [])+[a.binary,str(file),'--device',a.device,'--device-policy','round_robin_shared','--output',str(out/name),'--no-vis','--no-file-vis']+list(extra)
    r=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=180);(out/(name+'.log')).write_text(r.stdout)
    assert r.returncode==0,(name,r.stdout)
    m=json.loads((out/name/'metrics.json').read_text());values={}
    for s in m['systems'].values():
        for k,v in s.items():
            if k.endswith('solid_mean'):values['solid']=v
            if k.endswith('fluid_mean'):values['fluid']=v
        assert s['tangent_direction_relative_error']<1e-7,(name,s)
    assert abs(values['solid']-expected[0])<2e-8,(name,values,expected)
    assert abs(values['fluid']-expected[1])<2e-8,(name,values,expected)
    if c['solve']['mode']=='transient':assert abs(2*values['solid']+3*values['fluid']-1700)<1e-7
    records.append(dict(name=name,command=cmd,means=values,input_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),metrics=m))
# Independent scalar backward-Euler reference for a spatially uniform pair.
solid=400.
for step in range(3):
    lo,hi=340.,solid
    for _ in range(80):
        x=(lo+hi)/2;fluid=(1700-2*x)/3
        residual=2*(x-solid)/.1+2*(1+.001*(x-300))*(x-fluid)
        if residual>0:hi=x
        else:lo=x
    solid=(lo+hi)/2
expected=(solid,(1700-2*solid)/3)
run('joint-bdf',base,expected)
steady=copy.deepcopy(base);steady.pop('time');steady['solve']['mode']='steady'
s=steady['systems'][0];s['type']='composed'
for k in s['equation']['kernels'][:2]:k.pop('time_derivative');k['coefficient']=1
s['equation']['kernels'] += [dict(name='source_s',type='source',test_field='Ts',coefficient=620),dict(name='source_f',type='source',test_field='Tf',coefficient=80)]
steady['fields'][0]['initial_value']=300;steady['fields'][1]['initial_value']=250
run('celsius-joint',steady,(400,300))
frozen=copy.deepcopy(steady);k=frozen['systems'][0]['equation']['kernels'][2]
k['material_state']={'temperature':dict(field='Ts',unit='K',time_level='accepted')}
frozen['systems'][0]['equation']['kernels'][3]['coefficient']=600
frozen['systems'][0]['equation']['kernels'][4]['coefficient']=100
run('accepted-material-current-exchange',frozen,(400,300))
partition=copy.deepcopy(steady);partition['systems']=[]
for side,(field,other) in enumerate([('Ts','fluid'),('Tf','solid')]):
    member=copy.deepcopy(steady['systems'][0]);member['name']=field
    e=member['equation'];e['fields']=[field];e['kernels']=[e['kernels'][side],copy.deepcopy(e['kernels'][2]),e['kernels'][3+side]]
    exchange=e['kernels'][1];exchange['test_field']=field;exchange['bindings'][other]['time_level']='snapshot'
    e['observables']=[e['observables'][side]];partition['systems'].append(member)
partition['coupling']=dict(scheme='picard',relative_tolerance=1e-11,max_iterations=200)
run('frozen-partition',partition,(400,300))
if a.device=='cpu' and a.ranks==1:run('serial-assembled',steady,(400,300),['--no-pa','--execution','energy.tangent=assembled'])
(out/'summary.json').write_text(json.dumps(dict(binary_sha256=hashlib.sha256(pathlib.Path(a.binary).read_bytes()).hexdigest(),records=records),indent=2))
print('External paired exchange qualification passed')
