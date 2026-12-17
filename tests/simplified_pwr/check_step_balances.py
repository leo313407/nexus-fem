#!/usr/bin/env python3
"""Independently integrate the saved whole-U histories at every accepted step.

Each prefix is an ordinary application invocation from the same uniform start.
This is qualification orchestration, not a replacement time/physics runtime.
"""
import argparse,json,pathlib,shlex,subprocess,sys,yaml
import numpy as np
from make_inputs import case
from analyze import quantities,prescribed_mass_inflow

p=argparse.ArgumentParser();p.add_argument('--exe',required=True);p.add_argument('--output',required=True);a=p.parse_args()
out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);records=[]
def integral(path,n,thermal):
    v=np.fromstring(path.read_text(),sep=' ');assert int(v[0])==len(v)-1
    values=v[1:].reshape(n*n,-1)
    if thermal:
        assert values.shape[1]==4;weights=np.ones(4)/4
    else:
        assert values.shape[1]==9
        w=np.polynomial.legendre.leggauss(3)[1]/2;weights=np.outer(w,w).ravel()
    return float(np.sum(values@weights)*6/(n*n))
for newton in [False,True]:
    mode='newton' if newton else 'picard';finished=False
    for step in range(1,8):
        name=f'{mode}-step{step}';dest=out/name;d=case(6,newton,True)
        d['time'].update(max_steps=step,checkpoint_interval=1,checkpoint_directory=str(dest/'checkpoints'))
        card=out/(name+'.yaml');card.write_text(yaml.safe_dump(d,sort_keys=False))
        cmd=[sys.executable,str(pathlib.Path(__file__).with_name('run_case.py')),a.exe,str(card),str(dest),'--timeout','180']
        subprocess.run(cmd,stdout=subprocess.DEVNULL)
        ident=json.loads((dest/'identity.json').read_text());m=json.loads((dest/'run/metrics.json').read_text());q=quantities(m)
        assert m['time']['accepted_steps']==step
        assert ident['returncode']==(0 if m['pseudo_steady']['pseudo.converged'] else 2)
        checkpoint=dest/'checkpoints'/f'step-{step:08d}'
        accumulated={}
        for meta in checkpoint.rglob('local_storage.txt'):
            lines=meta.read_text().splitlines();assert lines[0]=='NEXUS_LOCAL_STORAGE_V1'
            for i,line in enumerate(lines[2:]):
                term,size=shlex.split(line)
                label='mass' if term.endswith('mass_storage') else ('solid' if 'solid' in term else 'fluid')
                # Partitioned systems use the unqualified name "storage".
                if term=='storage':label='solid' if '/solid/' in str(meta) else 'fluid'
                accumulated[label]=(integral(meta.parent/f'local_storage_{i}.vec',6,label!='mass')-
                                    integral(meta.parent/f'step_storage_{i}.vec',6,label!='mass'))/m['time']['dt']
        assert accumulated.keys()=={'mass','solid','fluid'},accumulated
        mass_in=prescribed_mass_inflow(dest/'run',m)
        mass_out=-q['pressure.balance.dirichlet_reaction']
        mass_error=abs(accumulated['mass']+mass_in+mass_out)/max(abs(mass_in),abs(mass_out),1.)
        power=q['solid.power'];inlet=q['fluid.balance.dirichlet_reaction'];outlet=q['fluid.energy_outlet'];wall=-q['solid.balance.dirichlet_reaction']
        energy_error=abs(accumulated['solid']+accumulated['fluid']-power-inlet+outlet+wall)/max(abs(power),abs(inlet),abs(outlet),abs(wall),1e8)
        pair_error=abs(q['solid.heat_exchange']+q['fluid.heat_exchange'])/max(abs(q['solid.heat_exchange']),1.)
        row=dict(name=name,identity=ident,time=m['time'],steady=m['pseudo_steady'],accumulation=accumulated,
                 mass=dict(inlet=mass_in,outlet_reaction=mass_out,relative_error=mass_error),
                 energy=dict(power=power,inlet_reaction=inlet,outlet=outlet,wall_out=wall,relative_error=energy_error),exchange_pair_error=pair_error)
        records.append(row);(out/'summary.json').write_text(json.dumps(records,indent=2))
        assert mass_error<=1e-6 and energy_error<=1e-6 and pair_error<=1e-12,row
        print(name,'mass',mass_error,'energy',energy_error,'steady',m['pseudo_steady']['pseudo.converged'],flush=True)
        if ident['returncode']==0:finished=True;break
    assert finished,mode
print('Every accepted prefix conserves whole-U/M accumulation with the boundary reactions.',flush=True)
