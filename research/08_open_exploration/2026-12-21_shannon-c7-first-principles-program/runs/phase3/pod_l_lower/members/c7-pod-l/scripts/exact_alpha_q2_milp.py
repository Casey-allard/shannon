"""Exact alpha(Q^2) MILP with row/column fibre clique inequalities.

Fix 0 in S (vertex-transitive). Free vertices: 1672 non-neighbours of 0 in Q^2.
Constraints: for each clique C of Q (294 Aut(Q)-images of an 8-clique):
   row:    sum_{(x,y): x in C} z_{xy} <= 4
   column: sum_{(x,y): y in C} z_{xy} <= 4
plus fixed z00=1. These are valid because union of row fibres over a clique of Q
is an independent set in Q (size<=4).  LP bound <=24.5.
"""
import itertools, json, time, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import scipy.sparse as sp

p=7
B3=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
H=(1,2,3)
def qrep(v):
    v0=v[0]%7; return ((v[1]-v0*H[1])%7,(v[2]-v0*H[2])%7)
S=sorted(set(qrep(x) for x in B3)); S0=[(0,0)]+S
T=set((a[0],a[1],b[0],b[1]) for a in S0 for b in S0 if not (a==(0,0) and b==(0,0)))
T=set(tuple(t%7 for t in x) for x in T)
G=[(a,b) for a in range(7) for b in range(7)]; gidx={g:i for i,g in enumerate(G)}
# vertices of Q^2: (x1,x2) first coord g1, second g2
def vid(g1,g2): return gidx[g1]*49+gidx[g2]
# free vertices: not in T and not 0
free=[v for v in range(2401) if v!=0 and not ((v//49//7, v//49%7, v%49//7, v%49%7) in T)]
# simpler decode
def dec(v):
    i=v//49; j=v%49; return (i//7,i%7,j//7,j%7)
T_check=set(T)
free=[v for v in range(2401) if v!=0 and dec(v) not in T_check]
print("free vertices",len(free),flush=True)
fidx={v:i for i,v in enumerate(free)}; nf=len(free)
# Aut(Q): linear stabilizer mats + translations
mats=[(0,2,6,3),(0,5,1,4),(1,0,0,1),(2,1,3,0),(5,6,4,0),(6,0,0,6)]
def applyl(M,g):
    a,b,c,d=M; return ((a*g[0]+b*g[1])%7,(c*g[0]+d*g[1])%7)
C0=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]
cliques=set()
for M in mats:
    for t1 in range(7):
        for t2 in range(7):
            img=frozenset((applyl(M,g)[0]+t1)%7 for g in [(v[0],v[1]) for v in C0]) # wrong apply below
# redo properly
cliques=set()
for M in mats:
    for t1 in range(7):
        for t2 in range(7):
            img=frozenset(((applyl(M,g)[0]+t1)%7,(applyl(M,g)[1]+t2)%7) for g in C0)
            cliques.add(img)
cliques=[sorted(c) for c in cliques]
print("num cliques",len(cliques),"sizes",set(len(c) for c in cliques),flush=True)
# build constraints
rows=[];cols=[];data=[];ub=[]; r=0
for C in cliques:
    Cset=set(C)
    cnt0=1 if (0,0) in Cset else 0
    # row constraint: sum over free (x,y) with x in C <=4; constant contribution from 0: z00 if x=0 in C (y any? row x=0 includes all z_{0,y}; free ones with x=0 are allowed? free excludes T; y must be such (0,y) allowed; plus z00=1)
    # Actually constraint is sum_{x in C} sum_y z_{xy} <=4. z00 contributes 1 if (0,0) in C. Other free vars with first coord in C.
    for v in free:
        a,b,c,d=dec(v)
        if (a,b) in Cset:
            rows.append(r); cols.append(fidx[v]); data.append(1.0)
    ub.append(4.0-cnt0); r+=1
    # column constraint
    for v in free:
        a,b,c,d=dec(v)
        if (c,d) in Cset:
            rows.append(r); cols.append(fidx[v]); data.append(1.0)
    ub.append(4.0-cnt0); r+=1
A=sp.csr_matrix((data,(rows,cols)),shape=(r,nf))
print("constraints",r,"nnz",A.nnz,flush=True)
t=time.time()
res=milp(c=-np.ones(nf), integrality=np.ones(nf), bounds=Bounds(0,1),
         constraints=LinearConstraint(A,-np.inf,np.array(ub)),
         options={"time_limit":int(sys.argv[1]) if len(sys.argv)>1 else 180, "mip_rel_gap":0.0})
dt=time.time()-t
out={"status":int(res.status),"message":str(res.message),"time":dt,"nf":nf,"nnz":int(A.nnz),"obj":None if res.fun is None else int(round(-res.fun)),"total":None if res.fun is None else int(round(-res.fun))+1,"dual":None if getattr(res,'mip_dual_bound',None) is None else float(res.mip_dual_bound)+1}
print(json.dumps(out),flush=True)
with open('outputs/exact_alpha_q2_milp.json','w') as f: json.dump(out,f,indent=1)
if res.x is not None:
    Sset=[0]+[free[i] for i in range(nf) if res.x[i]>0.5]
    out["S"]=[list(dec(v)) for v in Sset]
    with open('outputs/exact_alpha_q2_milp.json','w') as f: json.dump(out,f,indent=1)
