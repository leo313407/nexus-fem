#!/usr/bin/env python3
"""One active input dialect: typos and retired forms must not be silently ignored."""
import argparse,copy,json,pathlib,subprocess,tempfile
from case_tools import load_case
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--case',required=True);p.add_argument('--output',required=True);a=p.parse_args()
root=pathlib.Path(a.output);root.mkdir(parents=True,exist_ok=True)
root=pathlib.Path(tempfile.mkdtemp(prefix='run-',dir=root));base=load_case(pathlib.Path(a.case));records=[]
cases=[
 ('version2',lambda c:c.update(case_version=2),'case_version must be 3'),
 ('unknown-root',lambda c:c.update(typo=True),'Unknown case setting'),
 ('retired-coupling',lambda c:c.update(coupling_opts={'max_iter':1}),'Unknown case setting'),
 ('retired-mesh-name',lambda c:c['fields'][0].update(mesh_name='mesh'),'Unknown case.fields'),
 ('unknown-field',lambda c:c['fields'][0].update(typo=True),'Unknown case.fields'),
 ('retired-time-switch',lambda c:c.update(time={'enabled':False}),'Unknown case.time'),
 ('retired-settings',lambda c:c['systems'][0].update(settings={'solve_mode':'linear'}),'not a recognized system setting'),
 ('unknown-execution',lambda c:c['systems'][0].update(execution={'typo':True}),'execution'),
 ('wrong-execution-type',lambda c:c['systems'][0].update(execution={'bdf_order':'2'}),'execution'),
 ('execution-range',lambda c:c['systems'][0].update(execution={'bdf_order':4}),'range'),
 ('physical-reserved-control',lambda c:c['systems'][0].update(parameters={'bdf_order':2}),'reserved'),
 ('unconsumed-parameter',lambda c:c['systems'][0].update(parameters={'unused':1}),'Unknown component parameter'),
]
for name,change,error in [('valid',lambda c:None,None)]+cases:
 c=copy.deepcopy(base);change(c);card=root/(name+'.json');card.write_text(json.dumps(c))
 proc=subprocess.run([a.binary,str(card),'--device','cpu','--inspect'],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=30)
 (root/(name+'.log')).write_text(proc.stdout)
 if error:assert proc.returncode!=0 and error.lower() in proc.stdout.lower(),(name,proc.stdout)
 else:assert proc.returncode==0,(name,proc.stdout)
 records.append({'name':name,'returncode':proc.returncode,'expected_error':error})
(root/'summary.json').write_text(json.dumps(records,indent=2));print('Input dialect accepted:',root)
