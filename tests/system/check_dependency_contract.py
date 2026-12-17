#!/usr/bin/env python3
import argparse,copy,json,pathlib,subprocess,yaml
p=argparse.ArgumentParser();p.add_argument('--nexus',required=True);p.add_argument('--output',required=True);a=p.parse_args();out=pathlib.Path(a.output);out.mkdir(parents=True,exist_ok=True)
case={'case_version':3,'runtime':{'device':'cpu'},'modules':['diffusion'],
 'meshes':[{'name':'mesh','nx':2,'ny':2}],
 'fields':[{'name':n,'mesh':'mesh','family':'H1','order':1,'initial_value':1} for n in ['u','v','aux']],
 'coefficients':[{'name':'feedback','type':'coupled_expression','expression':'0.1*external_value',
                  'dependencies':{'external_value':{'system':'producer','input':'quantity_v','time_level':'accepted'}}}],
 'systems':[{'name':'producer','equation':{'fields':['u'],'kernels':[{'type':'mass','coefficient':1},{'type':'source','coefficient':1}]}},
            {'name':'consumer','equation':{'fields':['v'],'kernels':[{'type':'mass','coefficient':1},{'type':'source','coefficient':'feedback'}]}}],
 'coupling':{'transfers':[{'source':'producer','target':'consumer','source_field':'u','target_field':n,'purpose':'physics','input':inp,'frequency':'setup','method':'same_topology'} for n,inp in [('v','quantity_v'),('aux','quantity_aux')]]},
 'solve':{'mode':'steady'},'visualization':{'enabled':False},'output':{'metrics':'metrics.json'}}
for system, field in zip(case['systems'], ['u','v']):
 for index,kernel in enumerate(system['equation']['kernels']):
  kernel.update(name=kernel['type'],test_field=field)
  if kernel['type']=='mass':kernel['trial_field']=field
def inline(d):
 coefficient=copy.deepcopy(d.pop('coefficients')[0]);coefficient.pop('name')
 d['systems'][1]['equation']['kernels'][1]['coefficient']=coefficient
rows=[]
for name,change,error in [('positive',lambda d:None,None),('inline_yaml_rejected',inline,'coefficient must be a scalar'),
 ('duplicate',lambda d:d['coupling']['transfers'].append(copy.deepcopy(d['coupling']['transfers'][0])),'Duplicate coupling'),
 ('ambiguous_input',lambda d:d['coupling']['transfers'][1].update(input='quantity_v'),'Multiple producers'),
 ('missing_input',lambda d:d['coefficients'][0]['dependencies']['external_value'].update(input='absent'),'No producer'),
 ('wrong_producer',lambda d:d['coefficients'][0]['dependencies']['external_value'].update(system='other'),'producer mismatch')]:
 d=copy.deepcopy(case);change(d);dest=out/name;d['output']['directory']=str(dest.resolve());f=out/(name+'.yaml');f.write_text(yaml.safe_dump(d))
 r=subprocess.run([a.nexus,str(f.resolve()),'--no-vis','--no-file-vis'],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT);(out/(name+'.log')).write_text(r.stdout)
 if error:assert r.returncode!=0 and error in r.stdout,(name,r.stdout)
 else:
  assert r.returncode==0,r.stdout
  m=json.loads((dest/'metrics.json').read_text());edges=[r for r in m['dependencies'] if r['origin']=='transfer'];assert len(edges)==2
  reads=[r for r in m['dependencies'] if r['origin']=='coefficient'];assert any(r['input']=='quantity_v' and r['source_field']=='u' and r['level']=='accepted' and r['refresh']=='setup' for r in reads)
 rows.append({'name':name,'returncode':r.returncode})
(out/'summary.json').write_text(json.dumps(rows,indent=2));print('dependency binding qualification passed')
