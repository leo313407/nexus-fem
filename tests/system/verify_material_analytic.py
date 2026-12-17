#!/usr/bin/env python3
"""Independent exact Q1 temperature/flux/trace verification on two-layer.mesh."""
import json, math, sys
u=list(map(float,open(sys.argv[1]).read().split('Ordering: 0',1)[1].split()))
assert len(u)==6 and all(map(math.isfinite,u))
q=100/(.4/3+.6/.6); ti=400-q*.4/3
exact=[400,ti,300,400,ti,300]
error=norm=0.
for width,ids in ((.4,(0,1,4,3)),(.6,(1,2,5,4))):
    for x in ((1-1/math.sqrt(3))/2,(1+1/math.sqrt(3))/2):
        for y in ((1-1/math.sqrt(3))/2,(1+1/math.sqrt(3))/2):
            w=((1-x)*(1-y),x*(1-y),x*y,(1-x)*y)
            v=sum(wj*u[i] for wj,i in zip(w,ids)); e=sum(wj*exact[i] for wj,i in zip(w,ids))
            error+=width*.25*(v-e)**2; norm+=width*.25*e**2
left=-3*((u[1]+u[4])-(u[0]+u[3]))/(2*.4)
right=-.6*((u[2]+u[5])-(u[1]+u[4]))/(2*.6)
rel=math.sqrt(error/norm)
fluxerr=max(abs(left-q),abs(right-q),abs(left-right))/abs(q)
# Shared conforming interface dofs give equal traces on each side; additionally
# check each trace against the independent analytic value, not merely each other.
traceerr=max(abs(u[1]-ti),abs(u[4]-ti))/ti
assert rel<=1e-8 and fluxerr<=1e-8 and traceerr<=1e-8,(rel,fluxerr,traceerr,u)
print(json.dumps(dict(relative_L2=rel,flux_left=left,flux_right=right,relative_flux_error=fluxerr,relative_interface_error=traceerr)))
