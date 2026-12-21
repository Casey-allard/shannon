#!/usr/bin/env python3
r"""Phase10: max atom LP in P3, allowed Fourier lines/planes, hyperplane coset equality."""
import itertools, json, math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
def build_A(n):
    N=7**n; coords=list(itertools.product(range(7), repeat=n)); B=[0,1,2,5,6]
    freqs=[f for f in itertools.product(B, repeat=n) if any(f)]
    seen=set(); pairs=[]
    for f in freqs:
        neg=tuple((-x)%7 for x in f); key=tuple(sorted([f,neg]))
        if key in seen: continue
        seen.add(key); pairs.append(f)
    rows=[[1.0]*N]
    for k in pairs:
        cr=np.empty(N); sr=np.empty(N)
        for i,c in enumerate(coords):
            ang=2*math.pi*sum(k[j]*c[j] for j in range(n))/7
            cr[i]=math.cos(ang); sr[i]=math.sin(ang)
        rows.append(cr); rows.append(sr)
    return np.array(rows), np.array([1.0]+[0.0]*(len(rows)-1)), coords
A,b,coords=build_A(3); N=343
c=np.zeros(N); c[0]=1.0
res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method="highs")
p=res.x.copy(); p[p<1e-12]=0
Hval=-float(np.sum(p[p>0]*np.log(p[p>0]))); col=float(np.sum(p*p))
out={"n":3,"max_atom_p0":float(-res.fun),"max_atom_vertex_support":int((p>1e-9).sum()),
     "max_atom_vertex_H":Hval,"max_atom_vertex_collision":col,"target_collision":1/49,"H_floor":math.log(49),
     "passes_collision":col<=1/49+1e-12,"passes_H":Hval>=math.log(49)-1e-12}
# allowed Fourier lines and planes
def allowedZ(v):
    return any((x%7) in (3,4) for x in v)
def norm(v):
    v=tuple(x%7 for x in v)
    for x in v:
        if x!=0:
            inv=pow(x,-1,7); return tuple((y*inv)%7 for y in v)
pts=sorted({norm(v) for v in itertools.product(range(7),repeat=3) if v!=(0,0,0)})
allowed_lines=[v for v in pts if all(allowedZ(tuple((t*x)%7 for x in v)) for t in range(1,7))]
planes=set()
for v in pts:
    for w in pts:
        if v==w: continue
        P={tuple((a*v[i]+b*w[i])%7 for i in range(3)) for a in range(7) for b in range(7)}
        planes.add(tuple(sorted(P)))
allowed_planes=[P for P in planes if all(allowedZ(v) for v in P if v!=(0,0,0))]
out["allowed_fourier_lines"]=[list(v) for v in allowed_lines]
out["num_allowed_fourier_lines"]=len(allowed_lines)
out["num_allowed_fourier_planes"]=len(allowed_planes)
out["hyperplane_cosets"]={"count":len(allowed_lines)*7,"support":49,"H":math.log(49),"collision":1/49,
    "note":"all 8 allowed lines x 7 cosets =56 affine hyperplanes; uniform on each is feasible and attains equality; collision is convex so any mixture of them has collision<=1/49 and H>=ln49"}
with open(OUT/"01_max_atom_hyperplanes.json","w") as f: json.dump(out,f,indent=2)
print(json.dumps({k:v for k,v in out.items() if k!="allowed_fourier_lines"},indent=1))
