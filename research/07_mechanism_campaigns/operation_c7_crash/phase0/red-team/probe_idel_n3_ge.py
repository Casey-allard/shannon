#!/usr/bin/env python3
"""Red-team probe 3: the valid (>=) version of the IDel n=3 C=34 MILP (drop equality iv)."""
import itertools, numpy as np, time
from scipy.optimize import milp, LinearConstraint, Bounds
n=3; N=343; C=34
allt=list(itertools.product(range(7),repeat=n))
inB=lambda t: all(x in (0,1,6) for x in t)
D=[t for t in allt if not inB(t)]
reps=[]; seen=set()
for t in D:
    if t in seen: continue
    neg=tuple((-x)%7 for x in t); reps.append(t); seen.add(t); seen.add(neg)
nv=len(reps)
A=np.zeros((N,nv))
for r,xi in enumerate(allt):
    for j,t in enumerate(reps):
        v=sum(xi[i]*t[i] for i in range(n))%7
        A[r,j]=2*np.cos(2*np.pi*v/7)
print("nv",nv,"target",(C*C-C)//2, flush=True)
for lab, lo, hi in [("ge", (C*C-C)//2, np.inf)]:
    cons=[LinearConstraint(A, -float(C), np.inf), LinearConstraint(np.ones((1,nv)), lo, hi)]
    t0=time.time()
    res=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,float(C))),
             constraints=cons, options={"time_limit":60,"mip_rel_gap":0.0})
    print(lab,"status",int(res.status),"success",bool(res.success),str(res.message)[:120],"time",round(time.time()-t0,1), flush=True)
    if res.x is not None:
        x=np.round(res.x).astype(int); print("sum_reps",int(x.sum()),"minhat",float((C+A@x).min()),"max",int(x.max())); np.save("idel_n3_ge_x.npy", x)
        print("sum_d N(d) =", C+2*int(x.sum()), " vs C^2 =", C*C)
