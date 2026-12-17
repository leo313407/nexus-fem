#!/usr/bin/env python3
"""Maintain full, readable input cards. No runtime or physics implementation here."""
from pathlib import Path
import argparse,copy,math,yaml
ROOT=Path(__file__).resolve().parents[2]
# Homogenized interior square rod lattice. Historical source/input archives
# retain the former pebble-bed assumptions; this generator follows active cards.
ROD_DIAMETER=.0095; ROD_PITCH=.0126
EPS=1-math.pi*ROD_DIAMETER**2/(4*ROD_PITCH**2)
AREA_DENSITY=math.pi*ROD_DIAMETER/ROD_PITCH**2
OUTLET_PRESSURE=15.5e6
INITIAL_FLUX=3e18
BETA=.0065; LAMBDA=.0785
FREF=18.90-(1.04e-4+1.04e-2)*290
CREF=BETA*FREF*1e17/LAMBDA
FLOW=dict(porosity=EPS,resistance=1.7,gravity=-9.81)
HEAT=dict(porosity=EPS,energy_per_fission=3.204353268e-11,neutron_yield=2.43)
EXCHANGE=dict(alpha=4105.,area_density=AREA_DENSITY)
UNITS=dict(phi='1/(m2 s)',C='1/m3',Ts='K',Tf='K',p='Pa',u='m/s')
def binding(f,layer='current',refresh=None):
 d=dict(field=f,unit=UNITS[f],time_level=layer)
 if refresh:d['refresh']=refresh
 return d
def state(kind,layer):
 if kind=='nuclear':return dict(solid_temperature=binding('Ts',layer),fluid_temperature=binding('Tf',layer))
 return dict(temperature=binding('Ts' if kind=='solid' else 'Tf',layer))
def poly(provider,unit,coeff,maximum):
 return dict(provider=provider,unit=unit,execution='device_native',parameters={
  k:dict(value=v,unit=u) for k,v,u in zip(['c0','c1','c2','offset','minimum','maximum'],[*coeff,273.15,523.15,maximum],[unit,'('+unit+')/K','('+unit+')/K2','K','K','K'])})
def nuclear(provider,unit,coeff):
 keys=['c0','solid_slope','fluid_slope','offset','solid_minimum','solid_maximum','fluid_minimum','fluid_maximum']
 vals=[*coeff,273.15,523.15,2773.15,523.15,673.15]
 units=[unit,'('+unit+')/K','('+unit+')/K','K','K','K','K','K']
 return dict(provider=provider,unit=unit,execution='device_native',parameters={k:dict(value=v,unit=u) for k,v,u in zip(keys,vals,units)})
def kernel(name,kind,test,inputs={},params={},material=None,layer='snapshot',scale=1.,**more):
 d=dict(name=name,type=kind,test_field=test,bindings=inputs,parameters=params)
 if material:d.update(material_map=material,material_state=state(material,layer))
 if scale!=1:d['scale']=scale
 d.update(more);return d
def case(n=25,newton=False,pseudo=False,grouped_picard=True):
 lag='current' if newton else 'snapshot'
 def b(f,own=False,selfread=False):return binding(f,'current' if own else lag,'per_iteration' if selfread and not newton else None)
 def k(name,kind,test,inputs={},params={},material=None,**more):return kernel(name,kind,test,inputs,params,material,lag,**more)
 # A shared uniform 320 C, 3e18 start selects the measured rod-lattice basin.
 # The specified 290 C start remains a mandatory independent qualification;
 # cold Newton can reach the zero branch and is never called a positive result.
 fields=[dict(name=f,mesh='core',family='L2' if f=='C' else 'H1',order=0 if f=='C' else 1,quantity=q,unit=UNITS[f],initial_value=v) for f,q,v in [('phi','neutron_flux',INITIAL_FLUX),('C','precursor_density',BETA*(18.90-(1.04e-4+1.04e-2)*320)*INITIAL_FLUX/LAMBDA),('p','pressure',OUTLET_PRESSURE),('Ts','temperature',593.15),('Tf','temperature',593.15)]]
 mats=[dict(name='solid',phase='solid',model='analytic',properties={
  'pwr_heat_capacity':poly('HeatCapacity','J/(kg K)',[244.91,.0475,2.58e-5],2773.15),
  'pwr_conductivity':poly('Conductivity','W/(m K)',[7.81,-.0083,3.036e-6],2773.15)}),
 dict(name='fluid',phase='fluid',model='analytic',properties={
  'pwr_density':poly('Density','kg/m3',[598.24,2.93,-.00836],673.15),
  'pwr_heat_capacity':poly('HeatCapacity','J/(kg K)',[20600.,-126.,.2539],673.15),
  'pwr_conductivity':poly('Conductivity','W/(m K)',[.335,.0034,-8.82e-6],673.15)}),
 dict(name='nuclear',phase='solid',model='analytic',properties={
  'pwr_diffusivity':nuclear('NeutronDiffusivity','m',[.092,-2.75e-7,-2.75e-7]),
  'pwr_absorption':nuclear('AbsorptionSection','1/m',[15.22,3.46e-5,1.04e-5]),
  'pwr_production':nuclear('ProductionSection','1/m',[18.90,-1.04e-4,-1.04e-2])})]
 for material in mats:material['allowed_phases']=[material['phase']]
 def system(name,f,kernels,bc,scale,obs=None):
  return dict(name=name,type='composed',assembly='auto',equation=dict(fields=[f],kernels=kernels,boundary_conditions=bc,observables=[] if obs is None else obs),solver=dict(type='gmres',preconditioner='local_ilu',local_ilu=dict(fill_level=0,reordering='none'),relative_tolerance=1e-12,absolute_tolerance=1e-14,max_iterations=1000,krylov_dimension=200,print_level=0),execution=dict(field_scale=dict(phi=1e17,C=CREF,p=1e6,Ts=50.,Tf=50.)[f],residual_scale=scale,newton_relative_tolerance=1e-11,newton_absolute_tolerance=1e-10,newton_max_iterations=30))
 phi=system('neutron','phi',[
 k('leakage','NeutronDiffusion','phi',dict(field=b('phi',True)),material='nuclear'),
 k('absorption','Absorption','phi',dict(flux=b('phi',True)),material='nuclear'),
 k('prompt','Production','phi',dict(flux=b('phi',selfread=True)),material='nuclear',scale=-(1-BETA)),
 k('delayed','Decay','phi',dict(concentration=b('C')),dict(lambda_=LAMBDA),scale=-1)],
 [dict(name='extrapolation',type='robin',field='phi',h=1/2.1312,exterior_value=0,attributes=[1,2,3,4])],1e18)
 # Python's reserved word is only a generator detail; the public parameter is lambda.
 phi['equation']['kernels'][-1]['parameters']={'lambda':LAMBDA}
 precursor=system('precursor','C',[k('decay','Decay','C',dict(concentration=b('C',True)),{'lambda':LAMBDA}),k('birth','Production','C',dict(flux=b('phi')),material='nuclear',scale=-BETA)],[],1e16)
 rho_in=598.24+2.93*290-.00836*290**2
 pressure=system('pressure','p',[k('continuity','MassFlux','p',dict(pressure=b('p',True)),FLOW,'fluid')],
 [dict(name='inlet_mass',type='MassInlet',field='p',attributes=[1],parameters=dict(porosity=EPS,speed=5.),material_map='fluid',material_state=state('fluid',lag)),dict(name='outlet_pressure',type='dirichlet',field='p',attributes=[3],value=OUTLET_PRESSURE)],1e3)
 solid=system('solid','Ts',[k('conduction','Conduction','Ts',dict(field=b('Ts',True)),material='solid'),k('exchange','Exchange','Ts',dict(temperature=b('Ts',True),other=b('Tf')),EXCHANGE),k('fission','FissionHeat','Ts',dict(flux=b('phi')),HEAT,'nuclear',scale=-1)],
 [dict(name='cold_walls',type='dirichlet',field='Ts',attributes=[1,2,4],value=563.15),dict(name='top_wall',type='dirichlet',field='Ts',attributes=[3],value='top_temperature')],1e8)
 energy_inputs=dict(pressure=b('p'),temperature=b('Tf',True),temperature_gradient=b('Tf',True))
 outlet_inputs=dict(pressure=b('p'),temperature=b('Tf',True))
 out=kernel('outflow','EnergyOutflow','Tf',outlet_inputs,{**FLOW,'offset':273.15},'fluid',lag)
 out.pop('test_field');out['field']='Tf';out['attributes']=[3]
 fluid=system('fluid','Tf',[k('transport','EnergyFlux','Tf',energy_inputs,{**FLOW,'offset':273.15},'fluid'),k('exchange','Exchange','Tf',dict(temperature=b('Tf',True),other=b('Ts')),EXCHANGE)],
 [dict(name='inlet_temperature',type='dirichlet',field='Tf',attributes=[1],value=563.15),out],1e8)
 d=dict(case_version=3,modules=['simplified_pwr'],runtime=dict(device='cpu',device_policy='round_robin_shared'),meshes=[dict(name='core',nx=n,ny=n,lx=2.,ly=3.,parallel=True)],fields=fields,materials=mats,material_maps=[dict(name=m['name'],mesh='core',assignments=[dict(material=m['name'],attributes=[1])]) for m in mats],coefficients=[dict(name='top_temperature',type='TopTemperature',parameters=dict(offset=563.15,amplitude=50.,length=2.))],systems=[phi,precursor,pressure,solid,fluid],coupling=dict(scheme='auto',max_iterations=5000,relative_tolerance=1e-8,relaxation=.5,field_scales=dict(phi=1e17,C=CREF,p=1e6,Ts=50.,Tf=50.)),solve=dict(mode='steady',initialize=['pressure']),visualization=dict(enabled=False),output=dict(directory='results/simplified-pwr/steady-'+('newton' if newton else 'picard'),metrics='metrics.json'))
 for system in d['systems']:
  f=system['equation']['fields'][0]
  system['equation']['observables'].append(dict(name='balance',type='equation_balance',test_field=f,parameters=dict(decomposition='residual',absolute_reference=system['execution']['residual_scale'])))
 d['fields'].append(dict(name='u',mesh='core',family='L2',order=0,quantity='phase_velocity',unit='m/s',initial_value=0.))
 solid['equation']['observables'].append(kernel('power','FissionHeatIntegral','Ts',dict(flux=binding('phi')),HEAT,'nuclear','current'))
 for f,system,other in [('Ts',solid,'Tf'),('Tf',fluid,'Ts')]:
  system['equation']['observables'].append(kernel('heat_exchange','ExchangeIntegral',f,dict(temperature=binding(f),other=binding(other)),EXCHANGE,layer='current'))
 pressure['equation']['observables'].append(kernel('velocity','AxialVelocityIntegral','u',dict(pressure=binding('p')),FLOW,'fluid','current',output_field='u'))
 for label,attr in [('inlet',1),('outlet',3)]:
  pressure['equation']['observables'].append(kernel('mass_'+label,'MassOutflowIntegral','p',dict(pressure=binding('p')),FLOW,'fluid','current',attributes=[attr]))
  fluid['equation']['observables'].append(kernel('energy_'+label,'EnergyOutflowIntegral','Tf',dict(pressure=binding('p'),temperature=binding('Tf')),{**FLOW,'offset':273.15},'fluid','current',attributes=[attr]))
 # Residual-based streamline term uses the same value/flux responses. Nodal
 # thermal integration resolves reaction layers without a consistent-mass
 # oscillation; paired exchange and its integrals use the identical rule.
 for system in [solid,fluid]:
  for term in system['equation']['kernels']:term['integration_rule']='nodal'
  for term in system['equation']['observables']:
   if term['type'] in ['ExchangeIntegral','FissionHeatIntegral','EnergyOutflowIntegral']:term['integration_rule']='nodal'
 for term in fluid['equation']['boundary_conditions']:
  if term['type']=='EnergyOutflow':term['integration_rule']='nodal'
 fluid['equation']['kernels'].append(dict(name='streamline',type='streamline_residual',test_field='Tf',parameters=dict(direction=[0.,1.],strength=.5)))
 if pseudo:
  phi['equation']['kernels'].append(dict(name='storage',type='mass',test_field='phi',trial_field='phi',scale=1/2200.,time_derivative=True))
  precursor['equation']['kernels'].append(dict(name='storage',type='mass',test_field='C',trial_field='C',time_derivative=True))
  pressure['equation']['kernels'].append(k('mass_storage','FluidMass','p',params=dict(porosity=EPS),material='fluid',time_derivative=True))
  solid['equation']['kernels'].append(k('storage','SolidStorage','Ts',dict(temperature=b('Ts',True)),dict(porosity=EPS,solid_density=10960.,offset=273.15),'solid',time_derivative=True,integration_rule='nodal'))
  fluid['equation']['kernels'].append(k('storage','FluidStorage','Tf',dict(temperature=b('Tf',True)),dict(porosity=EPS,offset=273.15),'fluid',time_derivative=True,integration_rule='nodal'))
  for system in d['systems']:system['execution']['bdf_order']=1
  d['solve']['mode']='transient'
  d['time']=dict(initial=0.,final=1e12,dt=1000.,max_steps=1000,output_interval=0,checkpoint_interval=0,pseudo_steady=dict(residual_tolerance=1e-8,update_tolerance=1e-8,balance_tolerance=1e-6,min_dt=1e-8,max_dt=1e6,growth=2.,shrink=.5,max_retries=12))
  d['output']['directory']='results/simplified-pwr/pseudo-steady-'+('newton' if newton else 'picard')
 if newton:
  # At 15.5 MPa with small W, absolute-pressure gradient roundoff on fine
  # grids exceeds 1e-10. The inner threshold remains ten times tighter than
  # the unchanged 1e-8 full steady-residual acceptance requirement.
  d['solve']['groups']=[dict(name='coupled',equations=[s['name'] for s in d['systems']],solve_mode='nonlinear',newton=dict(relative_tolerance=1e-10,absolute_tolerance=1e-9,max_iterations=40,max_backtracks=20))]
  d['solve']['groups'][0]['newton']['print_level']=1
 if not newton and grouped_picard:
  # Three physics groups; five primary fields. The prompt source keeps its
  # refreshed Snapshot amplitude. Current reads within a group are solved
  # by the existing platform group machinery, including true BDF1 storage.
  owned={'neutron':{'phi','C'},'precursor':{'phi','C'},'pressure':{'p','Tf'},'fluid':{'p','Tf'}}
  for system in d['systems']:
   for term in system['equation']['kernels']+system['equation']['boundary_conditions']:
    for category in ['bindings','material_state']:
     for key,read in term.get(category,{}).items():
      if system['name']=='neutron' and term['name']=='prompt' and category=='bindings' and key=='flux':continue
      if read.get('field') in owned.get(system['name'],set()):
       read['time_level']='current';read.pop('refresh',None)
  d['solve']['groups']=[dict(name='neutronics',equations=['neutron','precursor'],solve_mode='auto'),
   dict(name='solid_group',equations=['solid'],solve_mode='auto'),
   dict(name='flow_energy',equations=['pressure','fluid'],solve_mode='nonlinear',
        newton=dict(relative_tolerance=1e-10,absolute_tolerance=1e-9,max_iterations=40,max_backtracks=20))]
  d['coupling'].update(relaxation_method='anderson',anderson_depth=8,relaxation=1.)
 # A steady solve emits a single final frame. Pseudo-time emits the real
 # initialized state, every second accepted step, and the final accepted state.
 d['coupling']['monitor_residual']=not newton
 d['output']['file_visualization']=dict(enabled=True,format='vtk',interval=2 if pseudo else 0)
 if pseudo:d['time']['output_interval']=2
 return copy.deepcopy(d)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--grid',type=int,default=100);p.add_argument('--output',type=Path,default=ROOT/'examples/simplified-pwr');a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
 for pseudo in [False,True]:
  for newton in [False,True]:
   d=case(a.grid,newton,pseudo);(a.output/(('pseudo-' if pseudo else '')+'steady-'+('newton' if newton else 'picard')+'.yaml')).write_text('# Homogenized PWR rod lattice, natural power; temperatures in K; pseudo-time is not physical time.\n'+yaml.safe_dump(d,sort_keys=False,allow_unicode=True))
