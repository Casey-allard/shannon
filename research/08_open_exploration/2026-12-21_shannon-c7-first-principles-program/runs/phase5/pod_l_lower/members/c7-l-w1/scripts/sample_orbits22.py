import json,itertools,time,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import lil_matrix,csr_matrix
from qh_common import *
# group perms on 49 vertices
verts=verts2(); idx={v:i for i,v in enumerate(verts)}; S0set=S0(B_LINES[0])
def gl2():
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7!=0: yield (a,b,c,d)
def applyM(M,x):
    a,b,c,d=M; return ((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7)
stabs=[M for M in gl2() if {applyM(M,x) for x in S0set if x!=(0,0)}=={x for x in S0set if x!=(0,0)}]
perms=[]
for M in stabs:
    base=[idx[applyM(M,v)] for v in verts]
    for t in itertools.product(range(7),repeat=2):
        perms.append([idx[((verts[base[i]][0]+t[0])%7,(verts[base[i]][1]+t[1])%7)] for i in range(49)])
print("perms",len(perms))
def canon(m):
    best=None
    for p in perms:
        img=tuple(m[p[i]] for i in range(49))
        if best is None or img<best: best=img
    return best
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
A=lil_matrix((len(cl),49))
for r,C in enumerate(cl):
    for i in C: A[r,i]=1
A=A.tocsr(); ones=np.ones((1,49)); Aall=csr_matrix(np.vstack([A.toarray(),ones]))
lb=np.r_[np.full(len(cl),-np.inf),22.0]; ub=np.r_[np.full(len(cl),4.0),22.0]
rng=np.random.default_rng(999)
orbits=set(); pats=[]
for t in range(25):
    # mix objective: some random weighted to favor 2s? just random
    c=-rng.random(49)*(1 if t%2==0 else 5)
    res=milp(c=c,integrality=np.ones(49),bounds=Bounds(0,4),constraints=LinearConstraint(Aall,lb,ub),options={'mip_rel_gap':0.0})
    if res.status!=0: continue
    m=tuple(int(round(x)) for x in res.x)
    c2=canon(m); orbits.add(c2); pats.append(m)
    print(t,"hist",{v:m.count(v) for v in set(m)},"new orbit?",c2==min(canon(x) for x in [m]),"distinct orbits so far",len(orbits),flush=True)
print("sampled",len(pats),"distinct orbits",len(orbits))
with open('outputs/sample_orbits22.json','w') as f: json.dump({'num_samples':len(pats),'distinct_orbits':len(orbits),'examples':[list(x) for x in pats]},f,indent=1)
