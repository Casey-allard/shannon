#!/usr/bin/env python3
"""Component decomposition exact/incumbent solver for d8 private-pair G_Q.
Splits the MILP over connected components of the augmented graph (q-conflict
edges + same-centre exclusivity pairs).  Saves tmax_d8_components_report.json.
"""
import numpy as np, json, os, time
from collections import defaultdict
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csc_matrix
W=os.path.dirname(os.path.abspath(__file__))
z=np.load(W+"/private_pairs_d8.npz")
centers=z["centers"].tolist(); qs=z["q"].astype(np.int64); d=8; m=len(centers)
edges=[]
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
groups=defaultdict(list)
for i,c in enumerate(centers): groups[c].append(i)
for g,idx in groups.items():
    for j in idx[1:]: union(idx[0],j)
comps=defaultdict(list)
for i in range(m): comps[find(i)].append(i)
print("augmented components",len(comps),"sizes",sorted([len(v) for v in comps.values()],reverse=True)[:15],flush=True)
def solve_component(nodes,tl):
    nodes=sorted(nodes); local={v:k for k,v in enumerate(nodes)}; n=len(nodes); nvar=2*n
    rows=[]; lo=[]; hi=[]
    for g,idx in groups.items():
        loc=[local[i] for i in idx if i in local]
        if len(loc)>1:
            rows.append([(i,1.0) for i in loc]); lo.append(-np.inf); hi.append(1.0)
    for i,j in edges:
        if i in local and j in local:
            a=local[i]; b=local[j]
            rows.append([(n+a,1),(n+b,1),(a,1),(b,1)]); lo.append(-np.inf); hi.append(3.0)
            rows.append([(n+a,1),(n+b,1),(a,-1),(b,-1)]); lo.append(-1.0); hi.append(np.inf)
    A=lil_matrix((len(rows),nvar))
    for r,terms in enumerate(rows):
        for col,val in terms: A[r,col]=val
    c=np.zeros(nvar); c[:n]=-1.0
    res=milp(c=c,integrality=np.ones(nvar),bounds=Bounds(np.zeros(nvar),np.ones(nvar)),
             constraints=LinearConstraint(csc_matrix(A),np.array(lo),np.array(hi)),
             options={"time_limit":tl,"mip_rel_gap":0})
    val=int(round(-res.fun)) if res.fun is not None else 0
    return dict(n=n,value=val,status=int(res.status),seconds=None,dual=None)
by_size=sorted(comps.values(),key=len,reverse=True)
res=[]; total=0; all_opt=True; t0=time.time()
for ci,nodes in enumerate(by_size):
    n=len(nodes)
    if n==1:
        r=dict(n=1,value=1,status=0); total+=1; res.append(r); continue
    tl=90 if n>=300 else (30 if n>=50 else 5)
    ts=time.time(); r=solve_component(nodes,tl); r["seconds"]=round(time.time()-ts,2)
    r["size"]=n; res.append(r); total+=r["value"]
    if r["status"]!=0: all_opt=False
    print("comp",ci,"size",n,"value",r["value"],"status",r["status"],"sec",r["seconds"],flush=True)
report=dict(M=12143,private_pairs=m,n_centers=len(groups),n_augmented_components=len(comps),
            total_tmax_collected=total,all_components_optimal=all_opt,
            center_upper_bound=len(groups),seconds=round(time.time()-t0,1),
            component_results=res)
with open(W+"/tmax_d8_components_report.json","w") as f: json.dump(report,f,indent=1)
print("TOTAL",total,"all_opt",all_opt,"sec",report["seconds"],flush=True)
