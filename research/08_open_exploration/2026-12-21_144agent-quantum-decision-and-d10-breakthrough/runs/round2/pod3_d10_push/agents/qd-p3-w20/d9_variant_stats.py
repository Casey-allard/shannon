#!/usr/bin/env python3
"""Private-pair census + G_Q stats + transversal MILP for the three d=9 variants
(Gao39652, Gao seed39644, product39636).  Appends to factor_private_stats.json.
"""
import numpy as np, json, os, itertools, time
from collections import Counter, defaultdict
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csc_matrix
W=os.path.dirname(os.path.abspath(__file__))
def census_and_pairs(pts,d=9):
    pts=np.array(pts,dtype=np.int64); n=len(pts); N=7**d; shape=(7,)*d
    strides=np.array([7**(d-1-k) for k in range(d)],dtype=np.int64)
    flat_idx=(pts*strides).sum(axis=1)
    code_flat=np.zeros(N,dtype=bool); code_flat[flat_idx]=True
    c=np.zeros(N,dtype=np.int16); c[flat_idx]=1; c=c.reshape(shape)
    for ax in range(d): c=np.roll(c,1,axis=ax)+c+np.roll(c,-1,axis=ax)
    cf=c.reshape(-1)
    priv_flat=np.flatnonzero((cf==1)&(~code_flat))
    OFF=np.array(list(itertools.product((-1,0,1),repeat=d)),dtype=np.int16)
    centers=[]; qs=[]
    for qf in priv_flat:
        q=np.array(np.unravel_index(int(qf),shape),dtype=np.int16)
        nb=(q+OFF)%7
        nbf=(nb.astype(np.int64)*strides).sum(axis=1)
        hits=nbf[code_flat[nbf]]
        assert len(hits)==1
        centers.append(int(hits[0])); qs.append([int(x) for x in q])
    centers=np.array(centers,dtype=np.int64)
    qs=np.array(qs,dtype=np.int64).reshape(-1,d)
    m=len(qs); edges=[]
    for i in range(m-1):
        diff=np.abs(qs[i+1:]-qs[i]); diff=np.minimum(diff,7-diff)
        hit=np.flatnonzero((diff<=1).all(axis=1))+i+1
        for j in hit: edges.append((i,int(j)))
    parent=list(range(m))
    def find(a):
        while parent[a]!=a: parent[a]=parent[parent[a]]; a=parent[a]
        return a
    def union(a,b):
        ra,rb=find(a),find(b)
        if ra!=rb: parent[rb]=ra
    for i,j in edges: union(i,j)
    comps={}
    for i in range(m): comps.setdefault(find(i),[]).append(i)
    return dict(d=d,M=n,N=N,private_count=m,n_centers=len(Counter(centers.tolist())),
                center_mult_hist={str(k):v for k,v in sorted(Counter(Counter(centers.tolist()).values()).items())},
                n_edges=len(edges),n_components=len(comps),
                component_sizes=sorted([len(v) for v in comps.values()],reverse=True)[:20],
                centers=centers.tolist(),q=qs.tolist(),edges=edges)
def exact_tmax(m,centers,edges,tl=60):
    if m==0: return dict(tmax=0,status=0,selected=[],colors=[],dual_bound=None)
    nvar=2*m; rows=[]; lo=[]; hi=[]
    groups=defaultdict(list)
    for i,c in enumerate(centers): groups[c].append(i)
    for g,idx in groups.items():
        if len(idx)>1:
            rows.append([(i,1.0) for i in idx]); lo.append(-np.inf); hi.append(1.0)
    for i,j in edges:
        rows.append([(m+i,1),(m+j,1),(i,1),(j,1)]); lo.append(-np.inf); hi.append(3.0)
        rows.append([(m+i,1),(m+j,1),(i,-1),(j,-1)]); lo.append(-1.0); hi.append(np.inf)
    A=lil_matrix((len(rows),nvar))
    for r,terms in enumerate(rows):
        for col,val in terms: A[r,col]=val
    c=np.zeros(nvar); c[:m]=-1.0
    res=milp(c=c,integrality=np.ones(nvar),bounds=Bounds(np.zeros(nvar),np.ones(nvar)),
             constraints=LinearConstraint(csc_matrix(A),np.array(lo),np.array(hi)),
             options={"time_limit":tl,"mip_rel_gap":0})
    x=res.x[:m] if res.x is not None else None
    selected=[int(i) for i in np.flatnonzero(x>0.5)] if x is not None else []
    colors=[int(round(res.x[m+i])) for i in selected] if x is not None else []
    dual=getattr(res,"mip_dual_bound",None)
    return dict(tmax=len(selected),status=int(res.status),selected=selected,colors=colors,
                dual_bound=None if dual is None else float(dual))
out_path=W+"/factor_private_stats.json"
with open(out_path) as f: out=json.load(f)
for name,path in [("d9",W+"/factor_d9.npy"),("d9_seed39644",W+"/factor_d9_seed39644.npy"),("d9_product39636",W+"/factor_d9_product39636.npy")]:
    if name in out["factors"]: 
        print("skip existing",name,flush=True); continue
    t0=time.time(); arr=np.load(path)
    info=census_and_pairs(arr,9)
    print(name,"M",info["M"],"private",info["private_count"],"centers",info["n_centers"],
          "edges",info["n_edges"],"comps",info["n_components"],"top",info["component_sizes"][:8],flush=True)
    r=exact_tmax(info["private_count"],info["centers"],info["edges"],tl=45)
    print(name,"tmax",r["tmax"],"status",r["status"],"dual",r["dual_bound"],"sec",round(time.time()-t0,1),flush=True)
    rec={"d":9,"M":info["M"],"private_count":info["private_count"],"n_centers":info["n_centers"],
         "center_mult_hist":info["center_mult_hist"],"n_edges_GQ":info["n_edges"],
         "n_components_GQ":info["n_components"],"component_sizes_top":info["component_sizes"],
         "tmax_transversal":r["tmax"],"tmax_milp_status":r["status"],
         "tmax_dual_bound":r["dual_bound"],
         "tmax_selected_pairs":r["selected"],"tmax_colors":r["colors"],"seconds":round(time.time()-t0,1)}
    out["factors"][name]=rec
    np.savez(W+f"/private_pairs_{name}.npz",centers=np.array(info["centers"],dtype=np.int64),q=np.array(info["q"],dtype=np.int64))
    with open(out_path,"w") as f: json.dump(out,f,indent=1)
print("DONE",flush=True)
