#!/usr/bin/env python3
"""Private-pair census and exact transversal-constraint analysis for factor
codes d=1..9 (and d9 variants). For each code I subset Z7^d:
  * exact blocker count c(q) for all q via separable cyclic 3^d box sums;
  * private pairs (r in I, q outside I, N[q] cap I={r});
  * exact graph G_Q on private pairs: edge i~j iff q_i coincides with q_j up to
    cyclic Chebyshev <=1.  A subset S of endpoint-disjoint private pairs admits
    independent complementary transversals P_H,P_V iff G_Q[S] is bipartite
    (orientation bits give a proper 2-colouring; r_i's are pairwise
    non-conflicting because r_i in I and q_i conflicts with no code point except
    its own r_i).  Pairs sharing a centre are mutually exclusive.
  * exact maximum t_max = max |S| by HiGHS MILP on (x_i selection, y_i colour).
Saves factor_private_stats.json and private_pairs_d<d>.npz (JSON for small).
"""
import numpy as np, json, os, itertools, time, sys
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csc_matrix, csr_matrix
W=os.path.dirname(os.path.abspath(__file__))
d_list=[1,2,3,4,5,6,7,8,9]
variants=[(9,"d9_seed39644"),(9,"d9_product39636")]
def census_and_pairs(pts,d):
    pts=np.array(pts,dtype=np.int64); n=len(pts); N=7**d; shape=(7,)*d
    strides=np.array([7**(d-1-k) for k in range(d)],dtype=np.int64)
    flat_idx=(pts*strides).sum(axis=1)
    code_flat=np.zeros(N,dtype=bool); code_flat[flat_idx]=True
    assert int(code_flat.sum())==n
    c=np.zeros(N,dtype=np.int16); c[flat_idx]=1; c=c.reshape(shape)
    for ax in range(d):
        c=np.roll(c,1,axis=ax)+c+np.roll(c,-1,axis=ax)
    cf=c.reshape(-1)
    priv_flat=np.flatnonzero((cf==1)&(~code_flat))
    # recover unique centre for each private q
    OFF=np.array(list(itertools.product((-1,0,1),repeat=d)),dtype=np.int16)
    centers=[]; qs=[]
    for qf in priv_flat:
        q=np.array(np.unravel_index(int(qf),shape),dtype=np.int16)
        nb=(q+OFF)%7
        nbf=(nb.astype(np.int64)*strides).sum(axis=1)
        hits=nbf[code_flat[nbf]]
        assert len(hits)==1,(d,int(qf),len(hits))
        centers.append(int(hits[0])); qs.append([int(x) for x in q])
    centers=np.array(centers,dtype=np.int64)
    qs=np.array(qs,dtype=np.int64).reshape(-1,d)
    # group by centre
    from collections import Counter
    cnt=Counter(centers.tolist())
    # conflict edges among q's
    edges=[]
    m=len(qs)
    if m>1:
        for i in range(m-1):
            diff=np.abs(qs[i+1:]-qs[i]); diff=np.minimum(diff,7-diff)
            hit=np.flatnonzero((diff<=1).all(axis=1))+i+1
            for j in hit: edges.append((i,int(j)))
    # connected components
    parent=list(range(m))
    def find(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]]; a=parent[a]
        return a
    def union(a,b):
        ra,rb=find(a),find(b)
        if ra!=rb: parent[rb]=ra
    for i,j in edges: union(i,j)
    comps={}
    for i in range(m): comps.setdefault(find(i),[]).append(i)
    return dict(d=d,M=n,N=N,private_count=m,n_centers=len(cnt),
                center_mult_hist={str(k):v for k,v in sorted(Counter(cnt.values()).items())},
                n_edges=len(edges),n_components=len(comps),
                component_sizes=sorted([len(v) for v in comps.values()],reverse=True)[:20],
                centers=centers.tolist(),q=qs.tolist(),edges=edges,
                edge_index={f"{i},{j}":1 for i,j in edges[:0]})
def exact_tmax(m,centers,edges,tl=60):
    if m==0: return dict(tmax=0,status=0,colors=None,selected=None)
    # variables x_0..x_{m-1}, y_0..y_{m-1}
    nvar=2*m
    rows=[]; lo=[]; hi=[]
    from collections import defaultdict
    groups=defaultdict(list)
    for i,c in enumerate(centers): groups[c].append(i)
    for g,idx in groups.items():
        if len(idx)>1:
            rows.append([(i,1.0) for i in idx]); lo.append(-np.inf); hi.append(1.0)
    for i,j in edges:
        # y_i + y_j + x_i + x_j <= 3
        rows.append([(m+i,1),(m+j,1),(i,1),(j,1)]); lo.append(-np.inf); hi.append(3.0)
        # y_i + y_j - x_i - x_j >= -1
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
    return dict(tmax=len(selected),status=int(res.status),selected=selected,colors=colors,
                fun=(float(res.fun) if res.fun is not None else None))
out={"factors":{}}
all_tasks=[(f"d{d}",d,os.path.join(W,f"factor_d{d}.npy")) for d in d_list]+[(name,d,os.path.join(W,f"factor_{name}.npy")) for d,name in variants]
for name,d,path in all_tasks:
    t0=time.time()
    arr=np.load(path)
    info=census_and_pairs(arr,d)
    print(name,"M",info["M"],"private",info["private_count"],"centers",info["n_centers"],
          "edges",info["n_edges"],"comps",info["n_components"],"topcomp",info["component_sizes"][:6],flush=True)
    r=exact_tmax(info["private_count"],info["centers"],info["edges"],tl=45)
    print(name,"tmax",r["tmax"],"milp_status",r["status"],"seconds_total",round(time.time()-t0,1),flush=True)
    info.pop("edges"); info.pop("edge_index")
    rec={"d":d,"M":info["M"],"private_count":info["private_count"],"n_centers":info["n_centers"],
         "center_mult_hist":info["center_mult_hist"],"n_edges_GQ":info["n_edges"],
         "n_components_GQ":info["n_components"],"component_sizes_top":info["component_sizes"],
         "tmax_transversal":r["tmax"],"tmax_milp_status":r["status"],
         "tmax_selected_pairs":r["selected"],"tmax_colors":r["colors"],
         "seconds":round(time.time()-t0,1)}
    out["factors"][name]=rec
    # persist full private pair data npz
    np.savez(os.path.join(W,f"private_pairs_{name}.npz"),
             centers=np.array(info["centers"],dtype=np.int64),q=np.array(info["q"],dtype=np.int64))
    with open(W+"/factor_private_stats.json","w") as f: json.dump(out,f,indent=1)
print("DONE",flush=True)
