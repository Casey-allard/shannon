#!/usr/bin/env python3
"""Two-layer slab clique-cover ceilings for splits along the four d4-factor
coordinates of the d9 product (persisted variant of slab_bounds.py, d4 part only).
Ceilings are conditional on alpha(C7^5)=367 (not globally proven; extensive prior
search found no d5 code of size >=368).
"""
import numpy as np, itertools, json, os, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csc_matrix
W=os.path.dirname(os.path.abspath(__file__))
A=[tuple(int(t) for t in row) for row in np.load(W+"/A108.npy")]
def cyc(a,b):
    d=abs(a-b); return min(d,7-d)
def neigh_set(pts):
    out=set()
    for p in pts:
        for off in itertools.product([-1,0,1], repeat=len(p)):
            out.add(tuple((p[i]+off[i])%7 for i in range(len(p))))
    return out
def clique_cover(U):
    n=len(U); adj=[0]*n
    for i in range(n):
        for j in range(i+1,n):
            if all(cyc(U[i][t],U[j][t])<=1 for t in range(3)):
                adj[i]|=1<<j; adj[j]|=1<<i
    cliques=[]
    def bk(R,P,X):
        if not P and not X:
            cliques.append(tuple(R)); return
        if P or X:
            u=0; best=-1; tmp=P|X
            while tmp:
                v=(tmp&-tmp).bit_length()-1; tmp&=tmp-1
                sc=(P&adj[v]).bit_count()
                if sc>best: best=sc; u=v
            cand=P&~adj[u]
        else: cand=0
        while cand:
            v=(cand&-cand).bit_length()-1; cand&=cand-1
            bk(R+[v],P&adj[v],X&adj[v])
            P&=~(1<<v); X|=1<<v
    bk([],(1<<n)-1,0)
    m=len(cliques); M=lil_matrix((n,m))
    for j,cl in enumerate(cliques):
        for i in cl: M[i,j]=1
    res=milp(c=np.ones(m),integrality=np.ones(m),bounds=Bounds(0,1),
             constraints=LinearConstraint(csc_matrix(M),np.ones(n),np.full(n,np.inf)),
             options={"time_limit":60,"mip_rel_gap":0})
    return float(res.fun),m
out=[]
t0=time.time()
for coord in range(4):
    rem=[j for j in range(4) if j!=coord]
    layers={c:[tuple(a[j] for j in rem) for a in A if a[coord]==c] for c in range(7)}
    for c in range(7):
        d=(c+1)%7
        Vc=[u for u in itertools.product(range(7),repeat=3) if u not in neigh_set(layers[(c-1)%7])]
        Vd=[u for u in itertools.product(range(7),repeat=3) if u not in neigh_set(layers[(d+1)%7])]
        Vunion=sorted(set(Vc)|set(Vd))
        cov,m=clique_cover(Vunion)
        rows=len(layers[c])+len(layers[d])
        rec=dict(coord=coord,slab=[c,d],product_u=rows,Vc=len(Vc),Vd=len(Vd),Vunion=len(Vunion),
                 n_maximal_cliques=m,min_clique_cover=cov,ceiling_u=cov,slack_u=cov-rows,
                 ceiling_points=cov*367)
        out.append(rec)
        print("d4 coord",coord,"slab",c,d,"product",rows,"|Vunion|",len(Vunion),"cover",cov,"slack_u",cov-rows,flush=True)
with open(W+"/slab_bounds_d4_report.json","w") as f:
    json.dump({"description":"2-layer slab clique-cover ceilings for d4-coordinate splits; conditional on alpha(C7^5)=367","rows":out,"seconds":round(time.time()-t0,1)},f,indent=1)
