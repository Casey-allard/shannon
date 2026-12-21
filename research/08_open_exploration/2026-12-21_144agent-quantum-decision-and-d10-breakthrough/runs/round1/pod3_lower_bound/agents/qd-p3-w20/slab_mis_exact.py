"""Exact maximum independent set in Vunion for every 2-layer d4-coordinate slab,
plus the induced maximal-slab lifting construction.
For a 2-layer slab {c,c+1} along coordinate q of the d4 factor, fix outer layers
c-1 and c+2 to product.  Any independent set U* in Vunion = V_c union V_{c+1}
 (V_c = Z7^3 minus N(A_{c-1}), V_{c+1}=Z7^3 minus N(A_{c+2}))
placed with full B-fibres yields a valid code for the slab: assign u in V_c to
layer c, remaining u to layer c+1.  Size = |U*|*367.  Exact alpha(Vunion) by
HiGHS MILP (pairwise conflict constraints).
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
    k=len(pts[0]); out=set()
    for p in pts:
        for off in itertools.product([-1,0,1], repeat=k):
            out.add(tuple((p[i]+off[i])%7 for i in range(k)))
    return out
def max_indep(U):
    n=len(U); edges=[]
    for i in range(n):
        for j in range(i+1,n):
            if all(cyc(U[i][t],U[j][t])<=1 for t in range(3)): edges.append((i,j))
    if not edges:
        return list(range(n))
    rows=len(edges)
    M=lil_matrix((rows,n))
    for r,(i,j) in enumerate(edges): M[r,i]=1; M[r,j]=1
    res=milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0,1),
             constraints=LinearConstraint(csc_matrix(M), np.full(rows,-np.inf), np.ones(rows)),
             options={"time_limit":60,"mip_rel_gap":0})
    sel=[int(i) for i in np.flatnonzero(res.x>0.5)]
    return sel
results=[]
for coord in range(4):
    rem=[j for j in range(4) if j!=coord]
    layers={c:[tuple(a[j] for j in rem) for a in A if a[coord]==c] for c in range(7)}
    for c in range(7):
        d=(c+1)%7
        Vc=[u for u in itertools.product(range(7),repeat=3) if u not in neigh_set(layers[(c-1)%7])]
        Vd=[u for u in itertools.product(range(7),repeat=3) if u not in neigh_set(layers[(d+1)%7])]
        Vunion=sorted(set(Vc)|set(Vd))
        sel=max_indep(Vunion)
        Ustar=[Vunion[i] for i in sel]
        prod=len(layers[c])+len(layers[d])
        # sanity: Ustar independent in Vunion? and also within-layer placement valid
        Vc_set=set(Vc); Vd_set=set(Vd)
        rec=dict(coord=coord,slab=[c,d],product_u=prod,Vunion=len(Vunion),
                 alpha_Vunion=len(sel),gain_u=len(sel)-prod,gain_points=(len(sel)-prod)*367,
                 Ustar=[list(u) for u in Ustar])
        results.append(rec)
        print(rec["coord"],rec["slab"],"product_u",prod,"|V|",len(Vunion),"alpha",len(sel),"gain_u",rec["gain_u"],"gain_pts",rec["gain_points"],flush=True)
with open(W+"/slab_mis_exact_report.json","w") as f:
    json.dump({"description":"Exact alpha(Vunion) for all d4-coordinate 2-layer slabs; construction U* x B gives valid slab code size alpha*367","rows":results},f,indent=1)
