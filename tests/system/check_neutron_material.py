"""Production two-group gradient material: nonconstant flux and current cross derivative."""
from pathlib import Path
import argparse,copy,json,math,hashlib,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--binary',required=True);p.add_argument('--output',required=True);a=p.parse_args()
r=Path(__file__).resolve().parents[2];o=Path(a.output).resolve();o.mkdir(parents=True,exist_ok=True);o=Path(__import__('tempfile').mkdtemp(prefix='run-',dir=o))
binary=Path(a.binary).resolve();base=yaml.safe_load((r/'modules/neutron_example/two-group.yaml').read_text())
base['modules']=['neutronics'];base.pop('materials');base.pop('material_maps');s=base['systems'][0];s.pop('material_map');s.pop('material_state')
s['equation']['kernels']=[k for k in s['equation']['kernels'] if k['type']!='Absorption']
for role in ['absorption','diffusion']:
 s['equation']['kernels'].append({'name':role,'type':'neutronics.two_group.'+role,'fields':['fast','thermal'],
  'parameters':{'diffusion':[1.,1.],'absorption':[2.,2.],'nu_fission':[0.,0.],'neutron_speed':[1.,1.],'downscatter':0.,'temperature_coefficients':[.01,.01,.01,.01,0.,0.,0.],'reference_temperature':300.},
  'bindings':{'temperature':{'field':'T','unit':'K','time_level':'current'}}})
s['equation']['boundary_conditions']=[{'name':'zero_'+f,'type':'dirichlet','field':f,'value':0.,'unit':'1/(m2 s)'} for f in ['fast','thermal']]
runs=[];means={}
def run(level,assembled=False):
 c=copy.deepcopy(base);name=level+('-assembled' if assembled else '')
 for k in c['systems'][0]['equation']['kernels']:
  if k['type'].startswith('neutronics.'):k['bindings']['temperature']['time_level']=level
 if assembled:c['meshes'][0]['parallel']=False;c['systems'][0].setdefault('execution',{})['tangent']='assembled'
 case=o/(name+'.yaml');case.write_text(yaml.safe_dump(c));dest=o/name
 cmd=[str(binary),str(case),'--device',a.device,'--no-vis','--no-file-vis','--output',str(dest),'--metrics','metrics.json']
 if a.device=='cuda':cmd+=['--pa']
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120);(o/(name+'.log')).write_text(p.stdout)
 row={'name':name,'command':cmd,'returncode':p.returncode};runs.append(row)
 assert p.returncode==0,p.stdout
 m=json.loads((dest/'metrics.json').read_text())['systems']['balance'];row['metrics']=m
 assert abs(m['T_mean']-330)<1e-8 and m['tangent_direction_relative_error']<1e-7,m
 assert 0<m['fast_mean']<.5 and 0<m['thermal_mean']<.5,m
 means[name]=[m['fast_mean'],m['thermal_mean']]
 (o/'summary.json').write_text(json.dumps({'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'runs':runs,'means':means},indent=2))
for level in ['current','snapshot','accepted']:run(level)
for level in ['snapshot','accepted']:
 for c,b in zip(means['current'],means[level]):assert abs(c/b-math.exp(-.3))<1e-8,(means,level)
if a.device=='cpu' and a.ranks==1:
 run('current',True)
 assert max(abs(x-y) for x,y in zip(means['current'],means['current-assembled']))<1e-9
print('Nonconstant flux gradient material and current cross direction passed')
