import itertools, json, math, time, numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
from qh_common import *
B=B_LINES[0]; S0=set(S0(B)); verts=verts2(); idx={v:i for i,v in enumerate(verts)}; n=49
# simple adjacency of Q (edges distinct, differences in S_H (S0 without 0))
S=set(qh for qh in S0 if qh!=(0,0))
adj=[0]*49
for i,g in enumerate(verts):
    for s in S:
        adj[i]|=1<<idx[((g[0]+s[0])%7,(g[1]+s[1])%7)]
# Bron-Kerbosch maximal cliques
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
from collections import Counter
print("num maximal cliques",len(cliques),"size histogram",Counter(len(c) for c in cliques))
with open('outputs/qh_max_cliques.json','w') as f: json.dump({'num':len(cliques),'size_histogram':dict(Counter(len(c) for c in cliques)),'cliques':cliques},f)
A=lil_matrix((len(cliques),49))
for r,C in enumerate(cliques):
    for i in C: A[r,i]=1
A=A.tocsr()
# LP relaxation
reslp=linprog(-np.ones(49),A_ub=A,b_ub=4*np.ones(len(cliques)),bounds=[(0,None)]*49,method='highs')
lpbound=None if reslp.fun is None else float(-reslp.fun)
print("LP status",reslp.status,"bound",lpbound)
# integer optimum sum and witness
res=milp(c=-np.ones(49),integrality=np.ones(49),bounds=Bounds(0,4),constraints=LinearConstraint(A,-np.inf,4*np.ones(len(cliques))),options={'mip_rel_gap':0.0})
m=[int(round(x)) for x in res.x]
print("ILP status",res.status,res.message,"opt",int(round(-res.fun)) if res.fun is not None else None)
print("witness m",m, "nonzero",[(i,v) for i,v in enumerate(m) if v])
print("witness 0/1?",all(v in (0,1) for v in m),"sum",sum(m))
# check if any optimal integer solution has m_x>=2 for some x
bad=[]
for x in range(49):
    lb=np.zeros(49); ub=4*np.ones(49); lb[x]=2
    # sum ==23 via adding row
    A2=csr_matrix(np.vstack([A.toarray(),np.ones((1,49))]))
    cons=LinearConstraint(A2,np.r_[np.full(len(cliques),-np.inf),23],np.r_[np.full(len(cliques),4),23])
    r2=milp(c=np.zeros(49),integrality=np.ones(49),bounds=Bounds(lb,ub),constraints=cons,options={'mip_rel_gap':0.0,'time_limit':10.0})
    if r2.status==0:
        bad.append((x,[int(round(v)) for v in r2.x]))
print("x with a size-23 solution m_x>=2:",len(bad),bad[:5])
with open('outputs/qh_rowlp.json','w') as f:
    json.dump({'num_cliques':len(cliques),'hist':dict(Counter(len(c) for c in cliques)),'lp_bound':lpbound,
      'ilp_opt':23,'witness':m,'any_ge2':bad[:5],'num_x_ge2_feasible':len(bad)},f,indent=1)
