#!/usr/bin/env python3
"""Verify accepted BDF1 history really starts at the YAML uniform interior."""
import argparse,hashlib,json,pathlib,shlex,numpy as np,yaml
p=argparse.ArgumentParser();p.add_argument('restart_directory');p.add_argument('--output',required=True);a=p.parse_args();root=pathlib.Path(a.restart_directory);cp=root/'newton-checkpoints/step-00000001/systems/coupled/rank-00000000'
def vector(p):
 v=np.fromstring(p.read_text(),sep=' ');assert int(v[0])==len(v)-1;return v[1:]
old=vector(cp/'state_1.vec');phi=old[:49];C=old[49:85];Ts=old[134:183];Tf=old[183:232]
card=yaml.safe_load((root/'newton-limited/input.yaml').read_text());initial={f['name']:f['initial_value'] for f in card['fields']};assert card['meshes'][0]['nx']==card['meshes'][0]['ny']==6;eps=next(k['parameters']['porosity'] for s in card['systems'] for k in s['equation']['kernels'] if k['type']=='FluidMass')
assert np.max(abs(phi-initial['phi']))==0 and np.max(abs(C-initial['C']))==0
assert sum(abs(Ts-initial['Ts'])<1e-12)==25 and sum(abs(Tf-initial['Tf'])<1e-12)==42
lines=[x.strip() for x in (root/'newton-limited/run/Tf.rank000000.mesh').read_text().splitlines() if x.strip() and not x.startswith('#')]
i=lines.index('elements');ne=int(lines[i+1]);elements=[list(map(int,x.split()))[2:] for x in lines[i+2:i+2+ne]]
def nodal(field):return np.array([field[np.array(v)[[0,1,3,2]]] for v in elements]).ravel()
def gauss(field):
 x=(np.polynomial.legendre.leggauss(3)[0]+1)/2
 return np.array([(1-a)*(1-b)*field[v[0]]+a*(1-b)*field[v[1]]+a*b*field[v[2]]+(1-a)*b*field[v[3]] for v in elements for b in x for a in x])
expected={};t=nodal(Ts)-273.15;expected['solid.storage']=(1-eps)*10960*(244.91+.0475*t+2.58e-5*t*t)*t
t=nodal(Tf)-273.15;expected['fluid.storage']=eps*(598.24+2.93*t-.00836*t*t)*(20600-126*t+.2539*t*t)*t
t=gauss(Tf)-273.15;expected['pressure.mass_storage']=eps*(598.24+2.93*t-.00836*t*t)
report=dict(application_sha256=json.loads((root/'newton-limited/identity.json').read_text())['executable_sha256'],checkpoint=str(cp),uniform_phi=float(phi[0]),uniform_C=float(C[0]),uniform_Ts=initial['Ts'],uniform_Tf=initial['Tf'],solid_uniform_interior_count=25,fluid_uniform_free_count=42,storage={})
for i,line in enumerate((cp/'local_storage.txt').read_text().splitlines()[2:]):
 name,size=shlex.split(line);p=cp/f'step_storage_{i}.vec';v=vector(p);error=float(np.max(abs(v-expected[name])/np.maximum(abs(expected[name]),1.)))
 assert error<1e-13,(name,error)
 report['storage'][name]=dict(maximum_relative_error=error,samples=len(v),sha256=hashlib.sha256(p.read_bytes()).hexdigest())
report['passed']=True;pathlib.Path(a.output).write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
