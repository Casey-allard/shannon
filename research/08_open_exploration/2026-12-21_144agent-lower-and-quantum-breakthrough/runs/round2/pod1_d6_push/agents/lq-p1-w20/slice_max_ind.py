import os, json, itertools, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
HERE=os.path.dirname(os.path.abspath(__file__))
START=os.path.normpath(os.path.join(HERE,"..","..","START_d6_M1120.json"))
with open(START) as f: d=json.load(f)
pts=[tuple(int(x) for x in p) for p in d["points"]]
slices=[set() for _ in range(7)]
for p in pts: slices[p[0]].add(tuple(p[1:]))
def N_of(U):
    out=set()
    for u in U:
        for a in (-1,0,1):
          for b in (-1,0,1):
            for c in (-1,0,1):
              for e in (-1,0,1):
                for g in (-1,0,1):
                  out.add(((u[0]+a)%7,(u[1]+b)%7,(u[2]+c)%7,(u[3]+e)%7,(u[4]+g)%7))
    return out
# precompute neighbor offsets tuple
OFF=[(a,b,c,e,g) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1) for e in (-1,0,1) for g in (-1,0,1)]
def close(u,v): return all(((u[k]-v[k])%7) in (0,1,6) for k in range(5))
for a in range(7):
    N=N_of(slices[(a-1)%7]|slices[(a+1)%7])
    A=[u for u in itertools.product(range(7),repeat=5) if u not in N]
    idx={u:i for i,u in enumerate(A)}
    rows=[];cols=[];vals=[]
    r=0
    t0=time.time()
    # build conflict edges within A via membership
    for i,u in enumerate(A):
        for off in OFF:
            v=tuple((u[k]+off[k])%7 for k in range(5))
            j=idx.get(v)
            if j is not None and j>i:
                rows += [r,r]; cols += [i,j]; vals += [1.0,1.0]; r+=1
    A_mat=coo_matrix((vals,(rows,cols)),shape=(r,len(A))).tocsr()
    res=milp(c=-np.ones(len(A)), constraints=LinearConstraint(A_mat,-np.inf,np.ones(r)), integrality=np.ones(len(A)), bounds=Bounds(0,1), options={"time_limit":30})
    alpha=-res.fun if res.fun is not None else None
    print(f"slice {a}: |A|={len(A)} |T|={len(slices[a])} alpha(A)={alpha} status={res.status} msg={res.message[:40]} nodes={getattr(res,'mip_node_count',None)} t={time.time()-t0:.1f}s", flush=True)
    if res.x is not None and alpha is not None and int(round(alpha))>len(slices[a]):
        newset=[A[i] for i in range(len(A)) if round(res.x[i])==1]
        print("  NEW LARGER SLICE FOUND size",len(newset),"vs",len(slices[a]))
        with open(f"slice_new_{a}.json","w") as f: json.dump({"slice":a,"size":len(newset),"points":[list(u) for u in newset]},f)
