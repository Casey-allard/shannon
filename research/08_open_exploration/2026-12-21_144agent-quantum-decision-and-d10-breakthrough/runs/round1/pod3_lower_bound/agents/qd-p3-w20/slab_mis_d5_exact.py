"""Exact alpha(Vunion) for every 2-layer slab of factor B (d=5, M=367).
Vunion = (Z7^4 \\ N(B_{c-1})) union (Z7^4 \\ N(B_{c+2})) in the remaining 4 coords.
If alpha(Vunion) > |B_c|+|B_{c+1}|, putting full A108 fibres on an independent set
of Vunion gives a valid slab code of size alpha*108 > product slab size.
"""
import numpy as np, itertools, json, os, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
W=os.path.dirname(os.path.abspath(__file__))
A=[tuple(int(t) for t in row) for row in np.load(W+"/A108.npy")]
B=[tuple(int(t) for t in row) for row in np.load(W+"/B367.npy")]
def cyc(a,b):
    d=abs(a-b); return min(d,7-d)
def neigh_set(pts):
    out=set()
    for p in pts:
        for off in itertools.product([-1,0,1], repeat=len(p)):
            out.add(tuple((p[i]+off[i])%7 for i in range(len(p))))
    return out
def max_indep(U, tl=40):
    n=len(U); arr=np.array(U,dtype=np.int64)
    # conflict matrix all pairs via numpy
    diff=np.abs(arr[:,None,:]-arr[None,:,:])
    diff=np.minimum(diff,7-diff)
    conf=(diff<=1).all(axis=2)
    iu=np.triu_indices(n,1)
    mask=conf[iu]
    ei=iu[0][mask]; ej=iu[1][mask]
    rows=len(ei); cols=n
    data=np.ones(2*rows,dtype=np.float64)
    rr=np.concatenate([np.arange(rows),np.arange(rows)])
    cc=np.concatenate([ei,ej])
    M=csr_matrix((data,(rr,cc)),shape=(rows,cols))
    res=milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0,1),
             constraints=LinearConstraint(M, np.full(rows,-np.inf), np.ones(rows)),
             options={"time_limit":tl,"mip_rel_gap":0})
    sel=[int(i) for i in np.flatnonzero(res.x>0.5)] if res.x is not None else []
    return sel, int(res.status), len(ei), res.fun
out=[]
for coord in range(5):
    rem=[j for j in range(5) if j!=coord]
    layers={c:[tuple(a[j] for j in rem) for a in B if a[coord]==c] for c in range(7)}
    for c in range(7):
        d=(c+1)%7
        Vc=[u for u in itertools.product(range(7),repeat=4) if u not in neigh_set(layers[(c-1)%7])]
        Vd=[u for u in itertools.product(range(7),repeat=4) if u not in neigh_set(layers[(d+1)%7])]
        Vunion=sorted(set(Vc)|set(Vd))
        t0=time.time()
        sel,status,nedges,fun=max_indep(Vunion)
        prod=len(layers[c])+len(layers[d])
        rec=dict(coord=coord,slab=[c,d],product_u=prod,Vunion=len(Vunion),alpha=len(sel),
                 gain_u=len(sel)-prod,gain_pts=(len(sel)-prod)*108,status=status,n_edges=nedges,
                 seconds=round(time.time()-t0,1),Ustar=[list(Vunion[i]) for i in sel])
        out.append(rec)
        print("d5 coord",coord,"slab",c,d,"product",prod,"|V|",len(Vunion),"alpha",len(sel),"gain_u",rec["gain_u"],"status",status,"edges",nedges,"sec",rec["seconds"],flush=True)
        with open(W+"/slab_mis_d5_report.json","w") as f:
            json.dump({"rows":out,"completed":len(out)},f,indent=1)
with open(W+"/slab_mis_d5_report.json","w") as f:
    json.dump({"description":"Exact alpha(Vunion) for all d5-coordinate 2-layer slabs; U* x A108 gives valid slab code","rows":out,"completed":len(out)},f,indent=1)
