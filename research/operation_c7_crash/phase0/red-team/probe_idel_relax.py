#!/usr/bin/env python3
"""Red-team probe 2: relax the IDel equality Sigma_d N(d)=C^2 to the PSD-implied >= C^2;
does D_int(7,2)=10 survive? (C=11 feasible?)"""
import itertools, numpy as np, time
from scipy.optimize import milp, LinearConstraint, Bounds

n=2; N=49; C=11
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
print("nv",nv, "sum-reps target for equality (C^2-C)/2=", (C*C-C)//2)

# 1) relaxed: sum_{reps} N_t >= (C^2-C)/2 (i.e. Sigma_d N(d) >= C^2)
for lab, lo, hi in [("ge", (C*C-C)//2, np.inf), ("eq", (C*C-C)//2, (C*C-C)//2)]:
    cons=[LinearConstraint(A, -float(C), np.inf),
          LinearConstraint(np.ones((1,nv)), lo, hi)]
    t0=time.time()
    res=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,float(C))),
             constraints=cons, options={"time_limit":300,"mip_rel_gap":0.0})
    print(lab, "status", res.status, "success", res.success, "msg", str(res.message)[:150], "time", round(time.time()-t0,1), flush=True)
    if res.x is not None:
        x=np.round(res.x).astype(int)
        print("  sum_reps", int(x.sum()), "max", int(x.max()), "minhat", float((C+A@x).min()), "nz", int((x>0).sum()))
        print("  x", x.tolist())
