"""Independent verification: the full set of 0/1 size-23 row-fibre supports is exactly one Aut(Q)-orbit (size147)."""
import numpy as np, json, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix, vstack
B3=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
def qrep(v):
    v0=v[0]%7; return ((v[1]-v0*2)%7,(v[2]-v0*3)%7)
S=set(qrep(x) for x in B3)
V=[(a,b) for a in range(7) for b in range(7)]; idx={g:i for i,g in enumerate(V)}
adj=[0]*49
for i,g in enumerate(V):
    for s in S: adj[i]|=1<<idx[((g[0]+s[0])%7,(g[1]+s[1])%7)]
maxc=[]
def bk(R,P,X):
    if not P and not X: maxc.append(R); return
    PX=P|X; best=-1;u=None;t=PX
    while t:
        v=(t&-t).bit_length()-1;t&=t-1;c=(P&adj[v]).bit_count()
        if c>best: best=c;u=v
    cand=P&~adj[u] if u is not None else P
    while cand:
        v=(cand&-cand).bit_length()-1;cand&=cand-1
        bk(R|(1<<v),P&adj[v],X&adj[v]);P&=~(1<<v);X|=1<<v
bk(0,(1<<49)-1,0)
cliques=[[i for i in range(49) if (c>>i)&1] for c in maxc]
rows=[];cols=[];data=[]
for r,C in enumerate(cliques):
    for x in C: rows.append(r);cols.append(x);data.append(1.0)
Ac=csr_matrix((data,(rows,cols)),shape=(len(cliques),49))
# rep from w1: (0,1,2,3,5,11,13,15,16,18,20,21,24,26,28,31,33,36,37,39,41,46,48)
rep=tuple([0,1,2,3,5,11,13,15,16,18,20,21,24,26,28,31,33,36,37,39,41,46,48])
mats=[(0,2,6,3),(0,5,1,4),(1,0,0,1),(2,1,3,0),(5,6,4,0),(6,0,0,6)]
def applyl(M,g):
    a,b,c,d=M; return ((a*g[0]+b*g[1])%7,(c*g[0]+d*g[1])%7)
orb=set()
for M in mats:
    for t1 in range(7):
        for t2 in range(7):
            orb.add(tuple(sorted(idx[((applyl(M,V[i])[0]+t1)%7,(applyl(M,V[i])[1]+t2)%7)] for i in rep)))
print("orbit size",len(orb))
# verify every orbit element satisfies clique constraints
for S0 in orb:
    for C in cliques:
        if sum(1 for x in C if x in set(S0))>4:
            print("ORBIT ELEMENT VIOLATES",S0); raise SystemExit
print("all orbit elements satisfy clique constraints")
# add no-good cuts sum_{x in S0} m_x <=22 for all orbit elements, solve binary sum=23 clique constraints
cutrows=[];cutub=[]
for S0 in orb:
    row=[1.0 if i in S0 else 0.0 for i in range(49)]
    cutrows.append(row); cutub.append(22.0)
Aall=vstack([Ac,csr_matrix(np.array(cutrows))]); ball=np.concatenate([4*np.ones(len(cliques)),np.array(cutub)])
res=milp(c=np.zeros(49),integrality=np.ones(49),bounds=Bounds(0,1),constraints=[LinearConstraint(Aall,-np.inf,ball),LinearConstraint(np.ones((1,49)),23,23)],options={"time_limit":120})
print("MILP status",res.status,res.message,"fun",res.fun)
out={"orbit_size":len(orb),"status":int(res.status),"message":str(res.message),"all_covered_infeasible":bool(res.status==2),"rep":list(rep)}
with open('outputs/verify_support_orbit.json','w') as f: json.dump(out,f,indent=1)
