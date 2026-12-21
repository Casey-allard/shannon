#!/usr/bin/env python3
"""Independent verification of the phase3 strengthened upper bound alpha(Q_H^2)<=23.
For independent S in Q^2, m_x=|S_x| (row fibre sizes) are integers 0..4 with
sum_{x in C} m_x <= alpha(Q)=4 for EVERY clique C of Q (row fibres over a clique
are disjoint and their union is independent in Q). Maximising sum m_x over all
integer m satisfying the constraints for ALL maximal cliques of Q is therefore
a rigorous upper bound on alpha(Q^2). We independently enumerate all maximal cliques
of Q (Bron-Kerbosch), solve the 49-variable ILP, and report LP/MILP values."""
import itertools, json, math, time
import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
P=7
def conn(b,c):
    S=set()
    for x in itertools.product((-1,0,1),repeat=3):
        if x==(0,0,0): continue
        S.add(((x[1]-b*x[0])%P,(x[2]-c*x[0])%P))
    return S
S=conn(2,3)
V=list(itertools.product(range(P),repeat=2)); n=49
adj=[0]*n
for i in range(n):
    for j in range(n):
        if i!=j and ((V[j][0]-V[i][0])%P,(V[j][1]-V[i][1])%P) in S:
            adj[i]|=1<<j
# Bron-Kerbosch with pivot
out=[]
def bk(R,P_,X):
    if not P_ and not X: out.append(R); return
    PX=P_|X; best=-1; u=None; t=PX
    while t:
        v=(t&-t).bit_length()-1; t&=t-1
        c=(P_&adj[v]).bit_count()
        if c>best: best=c; u=v
    cand=P_ if u is None else (P_&~adj[u])
    while cand:
        v=(cand&-cand).bit_length()-1; cand&=cand-1
        bk(R|(1<<v),P_&adj[v],X&adj[v])
        P_&=~(1<<v); X|=1<<v
bk(0,(1<<n)-1,0)
cliques=[[i for i in range(n) if (m>>i)&1] for m in out]
sizes={}
for C in cliques: sizes[len(C)]=sizes.get(len(C),0)+1
# verify each is clique and maximal
def is_clique(C):
    return all((adj[a]>>b)&1 for a,b in itertools.combinations(C,2))
allcl=all(is_clique(C) for C in cliques)
def maximal(C):
    Sx=set(C)
    for v in range(n):
        if v not in Sx and all((adj[v]>>u)&1 for u in C): return False
    return True
allmax=all(maximal(C) for C in cliques)
# ILP over row counts m_x in {0..4}
rows=[];cols=[];vals=[]
for r,C in enumerate(cliques):
    for x in C: rows.append(r); cols.append(x); vals.append(1.0)
A=coo_matrix((vals,(rows,cols)),shape=(len(cliques),n)).tocsr()
res=milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0,4),
         constraints=LinearConstraint(A,-np.inf,np.full(len(cliques),4.0)),
         options={"time_limit":120,"mip_rel_gap":0.0})
# LP relaxation
lp=linprog(c=-np.ones(n),A_ub=A,b_ub=np.full(len(cliques),4.0),bounds=[(0,4)]*n,method="highs")
outd={"n":n,"num_maximal_cliques":len(cliques),"size_distribution":sizes,
 "all_are_cliques":allcl,"all_are_maximal":allmax,
 "ILP_status":int(res.status),"ILP_message":str(res.message),"ILP_obj":None if res.fun is None else int(round(-res.fun)),
 "ILP_dual_bound":None if getattr(res,'mip_dual_bound',None) is None else float(res.mip_dual_bound),
 "ILP_m":None if res.x is None else [round(float(x),4) for x in res.x],
 "ILP_sum_m":None if res.x is None else float(res.x.sum()),
 "LP_status":int(lp.status),"LP_obj":None if not lp.success else float(-lp.fun),
 "rigorous_upper_alpha_Q2":None if res.fun is None or int(res.status)!=0 else int(round(-res.fun)),
 "rows_checked_sum":int(sum((res.x[i]>0.5) for i in range(n))) if res.x is not None else None}
# verify the returned m satisfies all clique constraints exactly
if res.x is not None:
    mi=[int(round(x)) for x in res.x]
    ok=all(sum(mi[i] for i in C)<=4 for C in cliques)
    outd["m_nonneg_int_le4"]=all(0<=x<=4 for x in mi); outd["m_satisfies_all_cliques"]=ok; outd["m_sum"]=sum(mi); outd["m_positive"]=mi.count(1)+mi.count(2)+mi.count(3)+mi.count(4)
print(json.dumps(outd,indent=2))
