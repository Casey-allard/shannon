"""Enumerate all 0/1 size-23 supports S0 in Z7^2 with |C cap S0|<=4 for every maximal clique C of Q."""
import json, numpy as np, itertools, time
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
row0=np.zeros(49); row0[0]=1.0
base=[LinearConstraint(Ac,-np.inf,4*np.ones(len(cliques))), LinearConstraint(np.ones((1,49)),23,23), LinearConstraint(row0.reshape(1,-1),1,1)]
sols=[]; t0=time.time()
while True:
    extra=[]
    for S0 in sols:
        row=np.zeros(49); 
        for x in S0: row[x]=1.0
        extra.append(LinearConstraint(row.reshape(1,-1),-np.inf,np.array([22.0])))
    r=milp(c=np.zeros(49),integrality=np.ones(49),bounds=Bounds(np.zeros(49),np.ones(49)),constraints=base+extra,options={"time_limit":10})
    if r.status!=0:
        print("stop status",r.status,r.message,"count",len(sols),"time",round(time.time()-t0,2)); break
    S0=tuple(i for i in range(49) if r.x[i]>0.5)
    assert len(S0)==23
    sols.append(S0)
    if len(sols)%50==0: print("found",len(sols),"time",round(time.time()-t0,1),flush=True)
    if len(sols)>8000: print("hit cap"); break
print("total supports",len(sols))
# group under Aut(Q)=Z7^2 semidirect C6
mats=[(0,2,6,3),(0,5,1,4),(1,0,0,1),(2,1,3,0),(5,6,4,0),(6,0,0,6)]
def applyl(M,g):
    a,b,c,d=M; return ((a*g[0]+b*g[1])%7,(c*g[0]+d*g[1])%7)
perms=[]
for M in mats:
    for t1 in range(7):
        for t2 in range(7):
            perm=[idx[((applyl(M,V[i])[0]+t1)%7,(applyl(M,V[i])[1]+t2)%7)] for i in range(49)]
            perms.append(perm)
print("aut size",len(perms))
# dedupe perms
seenp=set(); uperms=[]
for p in perms:
    t=tuple(p)
    if t not in seenp: seenp.add(t); uperms.append(p)
print("distinct aut",len(uperms))
solset=set(sols); reps=[]; covered=set()
for S0 in sols:
    if S0 in covered: continue
    orb=set()
    for p in uperms:
        img=tuple(sorted(p[x] for x in S0)); orb.add(img)
    covered|=orb; reps.append((S0,len(orb)))
print("num orbits",len(reps),"orbit sizes",sorted([o for _,o in reps]),flush=True)
json.dump({"supports":[list(s) for s in sols],"orbits":[{"rep":list(r),"size":sz} for r,sz in reps]},open('outputs/rowfibre_enum.json','w'))
