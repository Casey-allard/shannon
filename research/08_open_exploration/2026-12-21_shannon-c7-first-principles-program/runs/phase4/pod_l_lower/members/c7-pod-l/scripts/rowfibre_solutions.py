"""Enumerate size-23 integer solutions m of the row-fibre relaxation:
 m_x in {0,1,2,3,4}, sum_{x in C} m_x <= 4 for all 1379 maximal cliques C of Q, sum m=23."""
import json, numpy as np, itertools, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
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
# Check existence of any optimal solution with m_x>=2
for x in range(49):
    # maximize sum m with m_x>=2? just feasibility sum=23, m_x>=2
    lb=[0]*49; ub=[4]*49; lb[x]=2
    Aeq=np.ones((1,49))
    cons=[LinearConstraint(Ac,-np.inf,4*np.ones(len(cliques))), LinearConstraint(Aeq,23,23)]
    r=milp(c=np.zeros(49),integrality=np.ones(49),bounds=Bounds(lb,ub),constraints=cons,options={"time_limit":10})
    if r.status==0:
        print("found optimal solution with m_%d>=2:"%x,[int(round(v)) for v in r.x]); break
else:
    print("NO size-23 solution with any m_x>=2 (all are 0/1)")
# Enumerate 0/1 solutions up to limit
lb=[0]*49; ub=[1]*49
cons0=[LinearConstraint(Ac,-np.inf,4*np.ones(len(cliques))), LinearConstraint(np.ones((1,49)),23,23)]
sols=[]; t0=time.time(); ncuts=0
while True:
    r=milp(c=np.zeros(49),integrality=np.ones(49),bounds=Bounds(lb,ub),constraints=cons0+([LinearConstraint(np.array(nogoods),np.ones(len(sols)),np.ones(len(sols)))] if False else []),options={"time_limit":5})
