#!/usr/bin/env python3
"""A negative test must report its contract error, not merely crash or abort."""
import argparse, json, pathlib, subprocess
p=argparse.ArgumentParser()
group=p.add_mutually_exclusive_group(required=True)
group.add_argument('--expected')
group.add_argument('--contracts',type=pathlib.Path)
p.add_argument('command',nargs=argparse.REMAINDER)
a=p.parse_args()
command=a.command[1:] if a.command and a.command[0]=='--' else a.command
expected=a.expected;exit_code=1
if a.contracts:
 contracts=json.loads(a.contracts.read_text())
 cases=[pathlib.Path(x).name for x in command if pathlib.Path(x).name in contracts]
 assert len(cases)==1,('Expected exactly one negative input contract',cases)
 expected=contracts[cases[0]]['message'];exit_code=contracts[cases[0]]['exit_code']
r=subprocess.run(command,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=90)
print(r.stdout,end='')
assert r.returncode==exit_code and expected in r.stdout,(r.returncode,expected,r.stdout)
assert 'MFEM abort' not in r.stdout and 'MPI_Abort' not in r.stdout,r.stdout
