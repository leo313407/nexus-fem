#!/usr/bin/env python3
"""Read emitted Q1/Q0 fields by coordinates; never change or clip a solution."""
import argparse,json,math,pathlib,yaml
import numpy as np
FIELD_SCALE={'phi':1e17,'C':1.3127383439490443e17,'p':1e6,'Ts':50.,'Tf':50.,'u':5.}
ROW_SCALE={'neutron':1e18,'precursor':1e16,'pressure':1e3,'solid':1e8,'fluid':1e8}
def neutron_balance(directory):
    fields={f:field_values(directory,f)[0] for f in ['phi','C','Ts','Tf']}
    phi=fields['phi'];xs=sorted({x for x,z in phi});zs=sorted({z for x,z in phi})
    def at(f,x,z):return fields[f][(round(x,12),round(z,12))]
    points,weights=np.polynomial.legendre.leggauss(2);absorption=prompt=delayed=0.
    # Q0 centers sorted by x,z avoid rounding a midpoint of already rounded
    # vertex coordinates (e.g. the 1/6 center on a six-cell grid).
    centers=np.array([v for k,v in sorted(fields['C'].items())]).reshape((len(xs)-1,len(zs)-1))
    for ix,(x0,x1) in enumerate(zip(xs,xs[1:])):
      for iz,(z0,z1) in enumerate(zip(zs,zs[1:])):
        for xi,wx in zip(points,weights):
          for zi,wz in zip(points,weights):
            a=(xi+1)/2;b=(zi+1)/2
            def value(f):return (1-a)*(1-b)*at(f,x0,z0)+a*(1-b)*at(f,x1,z0)+a*b*at(f,x1,z1)+(1-a)*b*at(f,x0,z1)
            ts=value('Ts')-273.15;tf=value('Tf')-273.15;p=value('phi');weight=wx*wz*(x1-x0)*(z1-z0)/4
            absorption+=weight*(15.22+3.46e-5*ts+1.04e-5*tf)*p
            prompt+=weight*(1-.0065)*(18.90-1.04e-4*ts-.0104*tf)*p
            delayed+=weight*.0785*centers[ix,iz]
    sides={};samples=[]
    for side,axis,normal,edge,inside,grid in [('left',0,-1.,xs[0],xs[1],zs),('right',0,1.,xs[-1],xs[-2],zs),('bottom',1,-1.,zs[0],zs[1],xs),('top',1,1.,zs[-1],zs[-2],xs)]:
      robin=gradient=error2=scale2=0.
      for lo,hi in zip(grid,grid[1:]):
        for q,w in zip(points,weights):
          a=(q+1)/2;s=(1-a)*lo+a*hi
          def trace(f,d):return (1-a)*at(f,d,lo)+a*at(f,d,hi) if axis==0 else (1-a)*at(f,lo,d)+a*at(f,hi,d)
          ph=trace('phi',edge);diffusivity=.092-2.75e-7*(trace('Ts',edge)+trace('Tf',edge)-546.3)
          jg=-diffusivity*normal*(trace('phi',inside)-ph)/(inside-edge);jr=ph/2.1312;weight=w*(hi-lo)/2
          robin+=weight*jr;gradient+=weight*jg;error2+=weight*(jr-jg)**2;scale2+=weight*jr**2
          samples.append(dict(side=side,x=edge if axis==0 else s,z=s if axis==0 else edge,phi=ph,robin_current=jr,gradient_current=jg))
      sides[side]={'robin_integral':robin,'gradient_integral':gradient,'trace_relative_l2':math.sqrt(error2/max(scale2,1.))}
    leak=sum(s['robin_integral'] for s in sides.values());scale=max(abs(absorption),abs(prompt),abs(delayed),abs(leak),1e18)
    return dict(absorption=absorption,prompt=prompt,delayed=delayed,robin_leakage=leak,relative_balance=abs(absorption-prompt-delayed+leak)/scale,sides=sides),samples
def field_values(directory,field):
    values={};local=[]
    for gf in sorted(pathlib.Path(directory).glob(field+'.rank*.gf')):
        text=gf.read_text();data=np.fromstring(text.split('Ordering: 0',1)[1],sep=' ')
        mesh=[s.strip() for s in gf.with_suffix('.mesh').read_text().splitlines() if s.strip() and not s.lstrip().startswith('#')]
        vi=mesh.index('vertices');nv=int(mesh[vi+1])
        if mesh[vi+2]=='nodes':
            assert mesh[vi+4]=='FiniteElementCollection: H1_2D_P1' and mesh[vi+5]=='VDim: 2'
            order=mesh[vi+6];v=np.fromstring(' '.join(mesh[vi+7:]),sep=' ');assert len(v)==2*nv
            vertices=list(map(tuple,v.reshape((nv,2)) if order=='Ordering: 1' else v.reshape((2,nv)).T))
        else:
            dim=int(mesh[vi+2]);assert dim==2
            vertices=[tuple(map(float,s.split())) for s in mesh[vi+3:vi+3+nv]]
        if 'H1_2D_P1' in text:coordinates=vertices
        else:
            assert 'L2_2D_P0' in text,text[:150]
            ei=mesh.index('elements');ne=int(mesh[ei+1]);coordinates=[]
            for line in mesh[ei+2:ei+2+ne]:
                element=list(map(int,line.split()));assert element[1]==3
                coordinates.append(tuple(sum(vertices[i][d] for i in element[2:])/4 for d in range(2)))
        assert len(coordinates)==len(data),(gf,len(coordinates),len(data))
        local.append(len(data))
        for xy,value in zip(coordinates,data):
            key=tuple(round(x,12) for x in xy)
            if key in values:assert abs(values[key]-value)<1e-10*max(FIELD_SCALE[field],abs(value))
            values[key]=value
    assert values,(directory,field)
    return values,local
def quantities(metrics):
    result={}
    for system,items in metrics['systems'].items():
        for key,value in items.items():
            # Composed groups already qualify observations by their member.
            # Group names are application choices, not a postprocessing schema.
            qualified=key.split('.',1)[0] in ROW_SCALE
            result[key if qualified else system+'.'+key]=value
    return result
def prescribed_mass_inflow(directory,metrics):
    # Use the executed card so current and archived geometries remain auditable.
    candidates=[pathlib.Path(directory).parent/'input.yaml',pathlib.Path(metrics['case'])]
    card=next((p for p in candidates if p.is_file()),None)
    if card is None:raise RuntimeError('Mass audit requires the executed input card')
    d=yaml.safe_load(card.read_text());systems={s['name']:s for s in d['systems']}
    inlet=next(b for b in systems['pressure']['equation']['boundary_conditions'] if b['type']=='MassInlet')
    temperature=next(b['value'] for b in systems['fluid']['equation']['boundary_conditions'] if b['name']=='inlet_temperature')
    material=next(m for m in d['materials'] if m['name']=='fluid')['properties']['pwr_density']['parameters']
    v=lambda key:material[key]['value']
    theta=temperature-v('offset');rho=v('c0')+v('c1')*theta+v('c2')*theta**2
    return -d['meshes'][0]['lx']*inlet['parameters']['porosity']*rho*inlet['parameters']['speed']
def summarize(directory,positive=True):
    directory=pathlib.Path(directory);metrics=json.loads((directory/'metrics.json').read_text());q=quantities(metrics)
    report={'device':metrics['device'],'ranks':metrics['runtime']['mpi_size'],'power_W_per_m':q['solid.power'],
            'total_seconds':metrics['total_seconds'],'picard_iterations':metrics['picard_iterations'],
            'fixed_point_defect':metrics['picard_fixed_point_defect'],'pseudo_steady':metrics.get('pseudo_steady',{}),
            'time':metrics['time'],'fields':{},'scaled_free_residual':{},'balance':{}}
    for f in FIELD_SCALE:
        values,local=field_values(directory,f);data=np.array(list(values.values()))
        report['fields'][f]={'minimum':float(data.min()),'maximum':float(data.max()),'rms':float(np.sqrt(np.mean(data**2))),
                            'global_unique_dofs':len(data),'local_dofs':local}
    report['raw_primary_dofs']=sum(report['fields'][f]['global_unique_dofs'] for f in ['phi','C','p','Ts','Tf'])
    # Count actual coordinates constrained by the public boundary specification.
    constrained={}
    for f in ['phi','C','p','Ts','Tf']:
        v,_=field_values(directory,f)
        constrained[f]=int(sum((f=='p' and abs(z-3)<1e-12) or (f=='Tf' and abs(z)<1e-12) or
                           (f=='Ts' and (abs(x)<1e-12 or abs(x-2)<1e-12 or abs(z)<1e-12 or abs(z-3)<1e-12)) for x,z in v))
    report['essential_unique_dofs']=constrained;report['free_primary_dofs']=report['raw_primary_dofs']-sum(constrained.values())
    for row,scale in ROW_SCALE.items():
        report['scaled_free_residual'][row]=q[row+'.balance.free_residual_l2']/scale
        report['balance'][row]={k:q[row+'.balance.'+k] for k in ['raw_pairing','dirichlet_reaction','residual','residual_normalized']}
    exs=q['solid.heat_exchange'];exf=q['fluid.heat_exchange'];power=q['solid.power'];energy_out=q['fluid.energy_outlet']
    report['exchange_pair_relative']=abs(exs+exf)/max(1.,abs(exs),abs(exf))
    wall_out=-q['solid.balance.dirichlet_reaction'];inlet_reaction=q['fluid.balance.dirichlet_reaction']
    report['discrete_energy']={'power':power,'inlet_reaction':inlet_reaction,'outlet_advection':energy_out,'solid_wall_out':wall_out,
        'relative_defect':abs(power+inlet_reaction-energy_out-wall_out)/max(1e8,abs(power),abs(inlet_reaction),abs(energy_out),abs(wall_out))}
    mass_in=prescribed_mass_inflow(directory,metrics)
    mass_out=-q['pressure.balance.dirichlet_reaction']
    report['discrete_mass']={'inlet':mass_in,'outlet_reaction':mass_out,'relative_defect':abs(mass_in+mass_out)/abs(mass_in)}
    report['gradient_trace_mass']={'inlet':q['pressure.mass_inlet'],'outlet':q['pressure.mass_outlet'],
        'relative_defect':abs(q['pressure.mass_inlet']+q['pressure.mass_outlet'])/abs(mass_in)}
    report['neutron_balance'],_=neutron_balance(directory)
    report['positive_branch']=power>1e6 and report['fields']['phi']['minimum']>0 and report['fields']['C']['minimum']>0
    report['negative_roundoff_allowance']={f:1e-11*FIELD_SCALE[f] for f in ['phi','C']}
    report['passed']=metrics['exit_code']==0 and (report['positive_branch'] or not positive)
    report['passed'] &= all(report['fields'][f]['minimum']>=-report['negative_roundoff_allowance'][f] for f in ['phi','C'])
    report['passed'] &= max(report['scaled_free_residual'].values())<=1e-8 and report['exchange_pair_relative']<1e-12
    report['passed'] &= report['discrete_energy']['relative_defect']<=1e-6 and report['discrete_mass']['relative_defect']<=1e-6
    report['passed'] &= report['neutron_balance']['relative_balance']<=1e-6
    if metrics['solve_mode']=='transient':report['passed'] &= metrics['pseudo_steady'].get('pseudo.converged')==1
    report['passed']=bool(report['passed'])
    return report
def compare(reference,directory):
    result={}
    for f,scale in FIELD_SCALE.items():
        av,_=field_values(reference,f);bv,_=field_values(directory,f);assert av.keys()==bv.keys(),f+' coordinates differ'
        a=np.array([av[k] for k in sorted(av)]);b=np.array([bv[k] for k in sorted(av)])
        result[f]={'absolute_max':float(np.max(abs(a-b))),'relative_rms':float(np.linalg.norm(a-b)/max(np.linalg.norm(a),math.sqrt(len(a))*scale))}
    qa=quantities(json.loads((pathlib.Path(reference)/'metrics.json').read_text()));qb=quantities(json.loads((pathlib.Path(directory)/'metrics.json').read_text()))
    result['power_relative']=abs(qa['solid.power']-qb['solid.power'])/max(abs(qa['solid.power']),1e8)
    result['passed']=max(result[f]['relative_rms'] for f in FIELD_SCALE)<1e-5 and result['power_relative']<1e-5
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory');p.add_argument('--reference');p.add_argument('--allow-zero',action='store_true');p.add_argument('--output');a=p.parse_args()
    result=summarize(a.directory,not a.allow_zero)
    if a.reference:result['comparison']=compare(a.reference,a.directory);result['passed'] &= result['comparison']['passed']
    text=json.dumps(result,indent=2)
    if a.output:pathlib.Path(a.output).write_text(text)
    else:print(text)
    raise SystemExit(0 if result['passed'] else 1)
