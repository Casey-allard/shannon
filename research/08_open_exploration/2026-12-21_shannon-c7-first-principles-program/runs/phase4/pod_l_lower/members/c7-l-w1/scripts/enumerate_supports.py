import json, time, itertools, sys, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
from qh_common import *
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)
cliques=cl['cliques']
A=lil_matrix((len(cliques),49))
for r,C in enumerate(cliques):
    for i in C: A[r,i]=1
A=A.tocsr(); ones=np.ones((1,49))
Aall=csr_matrix(np.vstack([A.toarray(),ones]))
lb=np.r_[np.full(len(cliques),-np.inf),23.0]; ub=np.r_[np.full(len(cliques),4.0),23.0]
sols=[]; t0=time.time(); TL=float(sys.argv[1]) if len(sys.argv)>1 else 120.0
cuts=[]; cutrows=[]; cutb=[]
while True:
    if time.time()-t0>TL:
        print("TIME LIMIT after",len(sols),"solutions",flush=True); break
    if cutrows:
        Acsr=csr_matrix(np.vstack([Aall.toarray(),np.array(cutrows)]))
        cons=LinearConstraint(Acsr,np.r_[lb,np.full(len(cutrows),-np.inf)],np.r_[ub,np.array(cutb,dtype=float)])
    else:
        cons=LinearConstraint(Aall,lb,ub)
    res=milp(c=np.zeros(49),integrality=np.ones(49),bounds=Bounds(0,1),constraints=cons,options={'mip_rel_gap':0.0,'time_limit':20.0})
    if res.status!=0:
        print("stop status",res.status,res.message,"total",len(sols),"time",round(time.time()-t0,2),flush=True); break
    S=tuple(int(round(x)) for x in res.x)
    Sset=tuple(i for i,v in enumerate(S) if v>0.5)
    if Sset in sols: print("duplicate?!",flush=True); break
    sols.append(Sset)
    row=[0.0]*49
    for i in Sset: row[i]=1.0
    cutrows.append(row); cutb.append(22.0)
    if len(sols)%50==0: print("solutions",len(sols),"time",round(time.time()-t0,2),flush=True)
print("TOTAL SOLUTIONS",len(sols),"time",round(time.time()-t0,2))
# group action Aut(Q): translations + stabilizer matrices
def gl2():
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7!=0: yield (a,b,c,d)
verts=verts2(); idx={v:i for i,v in enumerate(verts)}; S0set=S0(B_LINES[0])
def applyM(M,x):
    a,b,c,d=M; return ((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7)
stabs=[M for M in gl2() if {applyM(M,x) for x in S0set if x!=(0,0)}=={x for x in S0set if x!=(0,0)}]
# build all 294 permutations on indices
perms=[]
for M in stabs:
    base=[idx[applyM(M,v)] for v in verts]
    for t in itertools.product(range(7),repeat=2):
        perm=[]
        for i,v in enumerate(verts):
            iv=verts[base[i]]; nv=((iv[0]+t[0])%7,(iv[1]+t[1])%7)
            perm.append(idx[nv])
        perms.append(perm)
print("perms",len(perms),"stabs",len(stabs))
def canon(S):
    best=None
    for p in perms:
        img=tuple(sorted(p[i] for i in S))
        if best is None or img<best: best=img
    return best
orbits={}
for S in sols:
    c=canon(S)
    orbits.setdefault(c,[]).append(S)
print("distinct Aut(Q) orbits",len(orbits))
for c,v in sorted(orbits.items(), key=lambda kv:(-len(kv[1]),kv[0])):
    print("orbit size",len(v),"rep",c)
with open('outputs/size23_supports.json','w') as f:
    json.dump({'sols':[list(s) for s in sols],'orbits':{','.join(map(str,k)): [list(s) for s in v] for k,v in orbits.items()},'nsol':len(sols),'norbits':len(orbits)},f)
