#!/usr/bin/env python3
"""Independent MILP check of alpha(Paley13)=3 and alpha(Paley13^2)=13 (H3 Paley13 witness)."""
import itertools, json, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
QR={1,3,4,9,10,12}
def adj_p13(i,j):
    if i==j: return False
    return ((i-j)%13) in QR
def alpha_milp(verts, adj, fixed=None, tl=60.0):
    # fixed: vertex forced into independent set -> restrict to its non-neighbours, add 1
    if fixed is not None:
        allow=[v for v in verts if v!=fixed and not adj(fixed,v)]
    else:
        allow=list(verts)
    pos={v:i for i,v in enumerate(allow)}; D=len(allow)
    rows=[];cols=[];cnt=0
    for i,u in enumerate(allow):
        for j,v in enumerate(allow):
            if j>i and adj(u,v):
                rows += [cnt,cnt]; cols += [i,j]; cnt+=1
    A=coo_matrix((np.ones(2*cnt),(rows,cols)),shape=(cnt,D)).tocsr() if cnt else None
    cons=LinearConstraint(A,-np.inf*np.ones(cnt),np.ones(cnt)) if cnt else None
    res=milp(c=-np.ones(D), integrality=np.ones(D), bounds=Bounds(0,1), constraints=cons,
             options={"time_limit":tl,"mip_rel_gap":0.0})
    val=None if res.fun is None else int(round(-res.fun))+(1 if fixed is not None else 0)
    return {"D":D,"edges":cnt,"status":int(res.status),"message":str(res.message),"value":val,
            "dual":None if getattr(res,'mip_dual_bound',None) is None else float(res.mip_dual_bound)-(1 if fixed is not None else 0)}
out={}
t=time.time(); out["alpha_P13"]=alpha_milp(list(range(13)),adj_p13,fixed=None,tl=30.0); out["time13"]=time.time()-t
# P13^2 vertices (i,j); adjacency iff (i==k or adj13(i,k)) and (j==l or adj13(j,l)) and not both equal
def adj2(a,b):
    (i,j),(k,l)=a,b
    if i==k and j==l: return False
    return (i==k or adj_p13(i,k)) and (j==l or adj_p13(j,l))
t=time.time(); verts2=list(itertools.product(range(13),repeat=2))
V=verts2
out["alpha_P13sq"]=alpha_milp(verts2,adj2,fixed=(0,0),tl=45.0); out["time169"]=time.time()-t
print(json.dumps(out,indent=2))
