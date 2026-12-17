"""Same input path, changed physical file; identity must use values, not path."""
from pathlib import Path
import argparse,copy,hashlib,json,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--binary',required=True);p.add_argument('--output',required=True);a=p.parse_args()
r=Path(__file__).resolve().parents[2];out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);out=Path(__import__('tempfile').mkdtemp(prefix='run-',dir=out))
binary=Path(a.binary).resolve();table=out/'physical-data.txt'
original=(r/'examples/neutronics/data/multigroup-4-properties.txt').read_text();table.write_text(original)
fields=[f'flux_{i}' for i in range(4)];data={'groups':4,'cross_sections_table_file':str(table),'scattering_table_file':str(r/'examples/neutronics/data/multigroup-4-scattering.csv')}
base={'case_version':3,'modules':['neutronics'],'meshes':[{'name':'mesh','nx':3,'ny':3,'parallel':True}],
 'fields':[{'name':f,'mesh':'mesh','family':'H1','order':1,'quantity':'neutron_flux','unit':'1/(m2 s)'} for f in fields],
 'systems':[{'name':'groups','type':'transient_composed','execution':{'bdf_order':2},'solver':{'type':'gmres','preconditioner':'block_diagonal','relative_tolerance':1e-11,'max_iterations':200},
  'equation':{'fields':fields,'kernels':[{'name':role,'type':'neutronics.'+role,'fields':fields,'parameters':data} for role in ['storage','removal']]+[{'name':'source','type':'source_family','fields':fields,'parameters':{'values':[1.,1.,1.,1.]}}]}}],
 'time':{'initial':0.,'final':.01,'dt':.01,'max_steps':1,'checkpoint_interval':1,'checkpoint_directory':str(out/'checkpoint')},'visualization':{'enabled':False}}
runs=[]
def run(name,c,error=None):
 case=out/(name+'.yaml');case.write_text(yaml.safe_dump(c));dest=out/name
 cmd=[str(binary),str(case),'--device',a.device,'--no-vis','--no-file-vis','--output',str(dest),'--metrics','metrics.json']
 if a.device=='cuda':cmd+=['--pa']
 if a.ranks>1:cmd=['/usr/local/mpich/bin/mpiexec','-n',str(a.ranks)]+cmd+['--device-policy','round_robin_shared']
 result=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120);(out/(name+'.log')).write_text(result.stdout)
 runs.append({'name':name,'command':cmd,'returncode':result.returncode,'expected_error':error,'table_sha256':hashlib.sha256(table.read_bytes()).hexdigest()})
 (out/'summary.json').write_text(json.dumps({'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'runs':runs},indent=2))
 if error:assert result.returncode!=0 and error in result.stdout,(name,result.stdout)
 else:assert result.returncode==0,(name,result.stdout)
run('seed',base)
restart=copy.deepcopy(base);restart['time'].update(final=.02,max_steps=2,checkpoint_interval=0,restart_from=str(out/'checkpoint'))
run('unchanged-data',restart)
try:
 table.write_text(original.replace('0.01','0.02'))
 run('reject-changed-values-same-path',restart,'metadata mismatch')
finally:table.write_text(original)
# Whitespace-only changes have the same resolved physical data and should work.
table.write_text(original.replace(' ', '  '));run('equivalent-data',restart);table.write_text(original)
print('Resolved multigroup physical-data identity passed')
