#!/usr/bin/env python3
"""Model qualification matrix, using the normal application for every solve."""
import argparse,copy,json,pathlib,subprocess,sys,yaml
from make_inputs import case,BETA,LAMBDA,FLOW,OUTLET_PRESSURE,INITIAL_FLUX
from analyze import summarize,compare
p=argparse.ArgumentParser();p.add_argument('--exe',required=True);p.add_argument('--output',required=True);p.add_argument('--suite',choices=['mesh','initials','seeds','steps','sensitivity','routes'],required=True);p.add_argument('--grid',type=int,default=10);p.add_argument('--mesh-grids',type=int,nargs='+',default=[25,50,100]);p.add_argument('--device',default='cpu');p.add_argument('--ranks',type=int,default=1);p.add_argument('--timeout',type=float,default=1800);a=p.parse_args()
out=pathlib.Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True);cases=[];rows=[]
def add(name,d,positive=True):cases.append((name,d,positive))
if a.suite=='mesh':
 for n in a.mesh_grids:add(f'newton-n{n}',case(n,True))
elif a.suite=='routes':
 for pseudo in [False,True]:
  for newton in [False,True]:add(('pseudo-' if pseudo else '')+'steady-'+('newton' if newton else 'picard'),case(a.grid,newton,pseudo))
elif a.suite=='initials':
 for temp in [563.15,593.15,623.15]:
  for seed in [1e16,1e17,1e18]:
   for newton in [False,True]:
    d=case(a.grid,newton);d['fields'][0]['initial_value']=seed;d['fields'][1]['initial_value']=BETA*(18.90-(1.04e-4+1.04e-2)*(temp-273.15))*seed/LAMBDA
    d['fields'][3]['initial_value']=d['fields'][4]['initial_value']=temp
    add(f'{"newton" if newton else "picard"}-T{temp}-seed{seed:g}',d,False)
 for pseudo in [False,True]:
  d=case(a.grid,False,pseudo);d['fields'][0]['initial_value']=d['fields'][1]['initial_value']=0.;d['fields'][3]['initial_value']=d['fields'][4]['initial_value']=563.15
  add(f'zero-pseudo{pseudo}',d,False)
elif a.suite=='seeds':
 for factor in [.1,10.]:
  for pseudo in [False,True]:
   for newton in [False,True]:
    d=case(a.grid,newton,pseudo)
    for f in d['fields'][:2]:f['initial_value']*=factor
    add(f'{"pseudo-" if pseudo else ""}{"newton" if newton else "picard"}-seed{factor*INITIAL_FLUX:g}',d,False)
elif a.suite=='steps':
 for dt in [500.,1000.,2000.]:
  for newton in [False,True]:
   d=case(a.grid,newton,True);d['time']['dt']=dt
   add(f'{"newton" if newton else "picard"}-dt{dt:g}',d)
 for temp in [563.15,623.15]:
  d=case(a.grid,False,True);d['fields'][3]['initial_value']=d['fields'][4]['initial_value']=temp
  d['fields'][1]['initial_value']=BETA*(18.90-(1.04e-4+1.04e-2)*(temp-273.15))*INITIAL_FLUX/LAMBDA
  add(f'picard-T{temp}',d)
elif a.suite=='sensitivity':
 for resistance,pressure in [(factor*FLOW['resistance'],OUTLET_PRESSURE) for factor in [.5,1.,2.]]+[(FLOW['resistance'],p) for p in [10e6,20e6]]:
  d=case(a.grid,True);d['fields'][2]['initial_value']=pressure
  d['systems'][2]['equation']['boundary_conditions'][1]['value']=pressure
  for s in d['systems']:
   for key in ['kernels','boundary_conditions','observables']:
    for term in s['equation'][key]:
     if 'resistance' in term.get('parameters',{}):term['parameters']['resistance']=resistance
  add(f'W{resistance:g}-p{pressure:g}',d)
for name,d,positive in cases:
 directory=out/name;original=out/(name+'.yaml');original.write_text(yaml.safe_dump(d,sort_keys=False))
 identity=directory/'identity.json'
 if not identity.exists() or 'returncode' not in json.loads(identity.read_text()):
  cmd=[sys.executable,str(pathlib.Path(__file__).with_name('run_case.py')),a.exe,str(original),str(directory),'--device',a.device,'--ranks',str(a.ranks),'--timeout',str(a.timeout)]
  subprocess.run(cmd,stdout=subprocess.DEVNULL)
 row=dict(name=name,**json.loads(identity.read_text()))
 if row['returncode']==0:
  row['result']=summarize(directory/'run',positive)
  if row['result']['positive_branch']:
   reference=next((r for r in rows if r.get('result',{}).get('positive_branch') and r['result']['raw_primary_dofs']==row['result']['raw_primary_dofs']),None)
   if reference and a.suite!='sensitivity':row['comparison']=compare(out/reference['name']/'run',directory/'run')
 rows.append(row);(out/'summary.json').write_text(json.dumps(rows,indent=2))
 print(name,'exit',row['returncode'],'positive',row.get('result',{}).get('positive_branch'),'passed',row.get('result',{}).get('passed'),'seconds',row.get('wall_seconds'),flush=True)
 if positive and (row['returncode'] or not row.get('result',{}).get('passed')):raise RuntimeError(name+' failed qualification')
print('Qualification matrix completed; inspect all recorded zero/failed initial branches.',flush=True)
