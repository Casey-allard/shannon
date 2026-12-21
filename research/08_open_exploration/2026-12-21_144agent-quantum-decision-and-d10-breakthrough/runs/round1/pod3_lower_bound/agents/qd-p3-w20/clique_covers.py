"""Exact clique-cover ceilings for domain-wall layers of the d9 product A108 x B367.
For a layer along a coordinate of one factor, with both adjacent layers fixed to the
product, the allowed pool is U x Z7^(other factor).  Any clique of U can carry at most
alpha(C7^other) points (projection is an independent set), so min clique cover(U) *
alpha_other is a rigorous ceiling.  We compute min clique cover(U) exactly via HiGHS.
"""
import numpy as np, itertools, json
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csc_matrix
import os
W=os.path.dirname(os.path.abspath(__file__))
A=[tuple(int(t) for t in row) for row in np.load(W+"/A108.npy")]
B=[tuple(int(t) for t in row) for row in np.load(W+"/B367.npy")]
def cyc(a,b):
    d=abs(a-b); return min(d,7-d)
def neigh_set(pts):
    k=len(pts[0]) if pts else 0
    out=set()
    for p in pts:
        for off in itertools.product([-1,0,1], repeat=k):
            out.add(tuple((p[i]+off[i])%7 for i in range(k)))
    return out
def clique_cover(U):
    n=len(U); k=len(U[0])
    adj=[0]*n
    for i in range(n):
        for j in range(i+1,n):
            if all(cyc(U[i][t],U[j][t])<=1 for t in range(k)):
                adj[i]|=1<<j; adj[j]|=1<<i
    cliques=[]
    def bk(R,P,X):
        if not P and not X:
            cliques.append(tuple(R)); return
        if P or X:
            u=0; best=-1; tmp=P|X
            while tmp:
                v=(tmp & -tmp).bit_length()-1; tmp &= tmp-1
                sc=(P & adj[v]).bit_count()
                if sc>best: best=sc; u=v
            cand = P & ~adj[u]
        else: cand=0
        while cand:
            v=(cand & -cand).bit_length()-1; cand &= cand-1
            bk(R+[v], P & adj[v], X & adj[v])
            P &= ~(1<<v); X |= 1<<v
    bk([], (1<<n)-1, 0)
    m=len(cliques)
    M=lil_matrix((n,m))
    for j,cl in enumerate(cliques):
        for i in cl: M[i,j]=1
    res=milp(c=np.ones(m), integrality=np.ones(m), bounds=Bounds(0,1),
             constraints=LinearConstraint(csc_matrix(M), np.ones(n), np.full(n,np.inf)),
             options={"time_limit":30,"mip_rel_gap":0})
    return dict(n=n,k=k,n_cliques=m,cover=float(res.fun),status=int(res.status),cliques=[list(c) for c in cliques])

out={"description":"Exact min clique cover of allowed U layers; ceiling = cover * alpha(other factor); conditional on alpha(C7^5)=367 / alpha(C7^4)=108 (unproven global optimum)."}
# split d4 factor: layers over 3 remaining d4 coords, other factor B (dim5, alpha_5 >= 367)
out["split_d4"]={}
for coord in range(4):
    rem=[j for j in range(4) if j!=coord]
    layers={c:[tuple(a[j] for j in rem) for a in A if a[coord]==c] for c in range(7)}
    rows=[]
    for c in range(7):
        Nm=neigh_set(layers[(c-1)%7]); Np=neigh_set(layers[(c+1)%7])
        U=[u for u in itertools.product(range(7),repeat=3) if u not in Nm and u not in Np]
        cc=clique_cover(U)
        rows.append(dict(layer=c,product_size=len(layers[c]),U_size=len(U),min_clique_cover=cc["cover"],
                         ceiling_if_alpha5_367=cc["cover"]*367,status=cc["status"],n_cliques=cc["n_cliques"]))
    out["split_d4"][str(coord)]=dict(layers=rows)
    print("d4 coord",coord,[(r["layer"],r["product_size"],r["min_clique_cover"]) for r in rows],flush=True)
# split d5 factor: layers over 4 remaining d5 coords, other factor A (dim4, alpha_4>=108)
out["split_d5"]={}
for coord in range(5):
    rem=[j for j in range(5) if j!=coord]
    layers={c:[tuple(b[j] for j in rem) for b in B if b[coord]==c] for c in range(7)}
    rows=[]
    for c in range(7):
        Nm=neigh_set(layers[(c-1)%7]); Np=neigh_set(layers[(c+1)%7])
        U=[u for u in itertools.product(range(7),repeat=4) if u not in Nm and u not in Np]
        cc=clique_cover(U)
        rows.append(dict(layer=c,product_size=len(layers[c]),U_size=len(U),min_clique_cover=cc["cover"],
                         ceiling_if_alpha4_108=cc["cover"]*108,status=cc["status"],n_cliques=cc["n_cliques"]))
    out["split_d5"][str(coord)]=dict(layers=rows)
    print("d5 coord",coord,[(r["layer"],r["product_size"],r["min_clique_cover"]) for r in rows],flush=True)
with open(W+"/clique_cover_report.json","w") as f: json.dump(out,f,indent=1)
