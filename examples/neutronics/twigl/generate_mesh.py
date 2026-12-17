#!/usr/bin/env python3
"""TWIGL Fig.19, SP-MI-17-96D3-A: cm units, 80x80 quarter core.

Material 1: central 24..56 square; material 2: adjacent left/bottom
rectangles; material 3: the remainder. The outer boundaries x=80,y=80
are zero flux and x=0,y=0 reflective. This is not the unrelated 3m mesh.
"""
import argparse
from pathlib import Path

def generate(path, spacing):
    n = round(80 / spacing)
    if abs(n * spacing - 80) > 1e-10 or any(abs(round(x/spacing)*spacing-x)>1e-10 for x in (24,56)):
        raise ValueError("Spacing must align with 24, 56, and 80 cm")
    def node(i,j): return j*(n+1)+i+1
    elements=[]
    for j in range(n):
        elements.extend([(1,[1,1,node(j,0),node(j+1,0)]),
                         (1,[2,2,node(n,j),node(n,j+1)]),
                         (1,[3,3,node(j+1,n),node(j,n)]),
                         (1,[4,4,node(0,j+1),node(0,j)])])
    for j in range(n):
        for i in range(n):
            x,y=(i+.5)*spacing,(j+.5)*spacing
            material=1 if 24<x<56 and 24<y<56 else 2 if (x<24 and 24<y<56) or (24<x<56 and y<24) else 3
            elements.append((3,[material,material,node(i,j),node(i+1,j),node(i+1,j+1),node(i,j+1)]))
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w') as f:
        f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n'+str((n+1)**2)+'\n')
        for j in range(n+1):
            for i in range(n+1):f.write(f'{node(i,j)} {i*spacing:.12g} {j*spacing:.12g} 0\n')
        f.write('$EndNodes\n$Elements\n'+str(len(elements))+'\n')
        for index,(kind,data) in enumerate(elements,1):f.write(f'{index} {kind} 2 '+ ' '.join(map(str,data))+'\n')
        f.write('$EndElements\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('output');p.add_argument('--spacing',type=float,default=2)
    a=p.parse_args();generate(a.output,a.spacing)
