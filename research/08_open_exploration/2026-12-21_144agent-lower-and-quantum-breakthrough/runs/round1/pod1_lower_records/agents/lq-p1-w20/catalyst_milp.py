import os, sys, time, json
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from catalyst_model import *
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
model=build_model()
comp=model["comp"]; weights=model["weights"]; n=model["neigh"]; masks=model["masks"]
# nonempty mask ids: 1..10
nz=[i for i in range(len(masks)) if weights[i]>0]
print("nz masks", [(i,masks[i],weights[i]) for i in nz])
nv=343*len(nz)
# var index for point u, mask slot j
slot={m:j for j,m in enumerate(nz)}
def vid(u,m): return u*len(nz)+slot[m]
c=np.zeros(nv)
for u in range(343):
    for m in nz: c[vid(u,m)]=-weights[m]
rows=[]; cols=[]; vals=[]; lb=[]; ub=[]; r=0
# per point occupancy <=1
for u in range(343):
    for m in nz:
        rows.append(r); cols.append(vid(u,m)); vals.append(1.0)
    lb.append(-np.inf); ub.append(1.0); r+=1
# singleton/mask pair incompatibilities on conflicting pairs
edges=set()
for u in range(343):
    for v in n[u]:
        a,b=(u,v) if u<v else (v,u)
        edges.add((a,b))
edges=sorted(edges)
print("#conflicting pairs",len(edges))
# For each pair, for ordered (m for u, m2 for v) incompatible (comp[m][m2] False)
for (u,v) in edges:
    for m in nz:
        for m2 in nz:
            if not comp[m][m2]:
                rows.csv if False else None
                rows.append(r); cols.append(vid(u,m)); vals.append(1.0)
                rows.append(r); cols.append(vid(v,m2)); vals.append(1.0)
                lb.append(-np.inf); ub.append(1.0); r+=1
print("after pair constraints rows",r, "edges",len(edges))
# edge-mask vs neighbor occupancy: for each u and edge mask em, for each v in n[u]:
# e[u,em] + sum_{m in nz} x[v,m] <= 1   (only need for em that is an "edge" mask? edge masks are those incompatible with ALL nonempty)
# Determine edge masks: nonempty m with comp[m][m2] False for all nonempty m2 (including m)
edge_masks=[m for m in nz if all(not comp[m][m2] for m2 in nz if weights[m2]>0)]
print("edge masks",edge_masks)
# For non-edge masks, incompatibilities already covered pairwise; so only edge masks need this
for u in range(343):
    for em in edge_masks:
        for v in n[u]:
            rows.append(r); cols.append(vid(u,em)); vals.append(1.0)
            for m2 in nz:
                rows.append(r); cols.append(vid(v,m2)); vals.append(1.0)
            lb.append(-np.inf); ub.append(1.0); r+=1
print("total rows",r,"nnz",len(rows))
A=coo_matrix((vals,(rows,cols)),shape=(r,nv)).tocsr()
constraints=LinearConstraint(A, np.array(lb), np.array(ub))
integrality=np.ones(nv)
bounds=Bounds(0,1)
import argparse
ap=argparse.ArgumentParser()
ap.add_argument("--time",type=float,default=120.0)
ap.add_argument("--gap",type=float,default=0.0)
ap.add_argument("--out",default="")
a=ap.parse_args()
t0=time.time()
res=milp(c=c, constraints=constraints, integrality=integrality, bounds=bounds,
         options={"time_limit":a.time,"mip_rel_gap":a.gap,"disp":False,"presolve":True})
print("status",res.status,res.message,"time",time.time()-t0)
print("fun",res.fun,"obj",-res.fun if res.fun is not None else None)
if res.x is not None:
    x=np.round(res.x).astype(int)
    arr=[0]*343
    for u in range(343):
        for m in nz:
            if x[vid(u,m)]: arr[u]=m
    print("feasible",assignment_feasible(model,arr),"obj",assignment_objective(model,arr))
    from collections import Counter
    print("counts",Counter(arr))
    if a.out:
        with open(a.out,"w") as f: json.dump({"objective":assignment_objective(model,arr),"masks":masks,"assignment":arr},f)
print("mip_node_count",getattr(res,"mip_node_count",None),"mip_gap",getattr(res,"mip_gap",None),"mip_dual_bound",getattr(res,"mip_dual_bound",None))
