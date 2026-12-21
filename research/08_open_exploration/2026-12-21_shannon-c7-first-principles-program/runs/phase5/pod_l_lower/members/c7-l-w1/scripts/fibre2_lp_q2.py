"""Stronger '2D fibre' LP for alpha(Q^2): variables z_{xy} in [0,1] (no edge constraints needed for an upper bound).
Valid constraints:
 (A) for every maximal clique C of Q and every y: sum_{x in C} z_{xy} <= 1
     (words with fixed second coordinate y and first coordinates in a clique of Q are pairwise adjacent in Q^2)
 (B) for every x and every maximal clique D of Q: sum_{y in D} z_{xy} <= 1
 (C) row fibre: for every maximal clique C of Q: sum_{x in C, y} z_{xy} <= 4
 (D) column fibre: for every maximal clique D: sum_{x, y in D} z_{xy} <= 4
 (P) for orbit 8-cliques C,D: sum_{x in C,y in D} z_{xy} <= 1
Objective max sum z.
"""
import json, numpy as np, itertools, time, sys
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
p=7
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
big=[C for C in cliques if len(C)==8]
rows=[];cols=[];data=[];ub=[];r=0
def addrow(vars_, b):
    global r
    for v in vars_:
        rows.append(r); cols.append(v); data.append(1.0)
    ub.append(b); r+=1
t0=time.time()
# A: C,y
for C in cliques:
    for y in range(49):
        addrow([x*49+y for x in C],1.0)
print("A rows",r,"t",round(time.time()-t0,1),flush=True)
# B: x,D
for x in range(49):
    for D in cliques:
        addrow([x*49+y for y in D],1.0)
print("B rows",r,"t",round(time.time()-t0,1),flush=True)
# C
for C in cliques:
    addrow([x*49+y for x in C for y in range(49)],4.0)
# D
for D in cliques:
    addrow([x*49+y for x in range(49) for y in D],4.0)
# P
for C in big:
    for D in big:
        addrow([x*49+y for x in C for y in D],1.0)
print("all rows",r,"nnz",len(rows),"build time",round(time.time()-t0,1),flush=True)
A=csr_matrix((data,(rows,cols)),shape=(r,2401)); ub=np.array(ub)
t=time.time(); res=linprog(-np.ones(2401),A_ub=A,b_ub=ub,bounds=[(0,1)]*2401,method='highs')
print("LP status",res.status,res.message,"time",round(time.time()-t,1),"LP bound",None if res.fun is None else -res.fun,flush=True)
out={"rows":r,"nnz":len(rows),"lp_status":int(res.status),"lp_bound":None if res.fun is None else float(-res.fun)}
with open('outputs/fibre2_lp_q2.json','w') as f: json.dump(out,f,indent=1)
print('BOUND',out,flush=True)
