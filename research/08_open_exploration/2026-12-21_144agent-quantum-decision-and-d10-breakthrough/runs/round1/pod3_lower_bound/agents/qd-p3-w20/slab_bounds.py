"""Two-layer slab upper bounds for domain-wall reoptimisation of d9 product.
Split along one coordinate c0 of a factor; fix the two outer neighbouring layers to
their product slices and vary two adjacent layers {c,c+1} jointly.
For d4-split: the remaining 3 d4 coords u sit in V_c (for layer c) or V_{c+1}
  (for layer c+1), where V_c = Z7^3 \\ N(A_{c-1}), V_{c+1}=Z7^3 \\ N(A_{c+2}).
  On any clique of u's the whole slab projects injectively to an independent set in
  C7^5 (all x0 in two adjacent values and u's pairwise adjacent), so total on the
  slab <= min_clique_cover(V_c union V_{c+1}) * alpha(C7^5).
For d5-split: analogous with a in C7^4 and coefficient alpha(C7^4).
Ceilings are conditional on alpha(C7^5)=367 and alpha(C7^4)=108 respectively.
"""
import numpy as np, itertools, json, os
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csc_matrix
W=os.path.dirname(os.path.abspath(__file__))
A=[tuple(int(t) for t in row) for row in np.load(W+"/A108.npy")]
B=[tuple(int(t) for t in row) for row in np.load(W+"/B367.npy")]
def cyc(a,b):
    d=abs(a-b); return min(d,7-d)
def neigh_set(pts):
    k=len(pts[0])
    out=set()
    for p in pts:
        for off in itertools.product([-1,0,1], repeat=k):
            out.add(tuple((p[i]+off[i])%7 for i in range(k)))
    return out
def clique_cover(U):
    n=len(U)
    if n==0: return 0.0,0
    k=len(U[0]); adj=[0]*n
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
             options={"time_limit":60,"mip_rel_gap":0})
    return float(res.fun), m
out={}
for tag,fac,other,alpha_other in [("d4",A,None,367),("d5",B,None,108)]:
    red=4 if tag=="d4" else 5
    out[tag]=[]
    for coord in range(red):
        rem=[j for j in range(red) if j!=coord]
        layers={c:[tuple(a[j] for j in rem) for a in fac if a[coord]==c] for c in range(7)}
        for c in range(7):
            d=(c+1)%7
            # outer neighbours: layer c-1 fixed, layer d+1 fixed
            Vc=[u for u in itertools.product(range(7),repeat=red-1) if u not in neigh_set(layers[(c-1)%7])]
            Vd=[u for u in itertools.product(range(7),repeat=red-1) if u not in neigh_set(layers[(d+1)%7])]
            Vunion=sorted(set(Vc)|set(Vd))
            cov,m=clique_cover(Vunion)
            rows=len(layers[c])+len(layers[d])
            # also individual-layer allowed sets for info
            out[tag].append(dict(coord=coord,slab=[c,d],product_slab_size=rows,
                                 Vc=len(Vc),Vd=len(Vd),Vunion=len(Vunion),n_cliques=m,
                                 min_clique_cover=cov,ceiling=cov*alpha_other,
                                 slack_vs_product=cov*alpha_other-rows*alpha_other))
            print(tag,"coord",coord,"slab",c,d,"product",rows,"Vc,Vd,Union",len(Vc),len(Vd),len(Vunion),"cover",cov,"ceiling",cov*alpha_other,"slack_units",cov-rows,flush=True)
with open(W+"/slab_bounds_report.json","w") as f: json.dump({"description":"2-layer slab clique-cover ceilings (conditional on alpha4=108, alpha5=367)","rows":out},f,indent=1)
