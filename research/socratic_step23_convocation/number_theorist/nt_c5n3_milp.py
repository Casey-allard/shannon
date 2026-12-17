import itertools, numpy as np, time, json
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
def build(q,n):
    N=q**n; allt=list(itertools.product(range(q),repeat=n))
    inB=lambda t: all(x in (0,1,q-1) for x in t)
    D=[t for t in allt if not inB(t)]
    reps=[]; seen=set()
    for t in D:
        if t in seen: continue
        neg=tuple((-x)%q for x in t); reps.append(t); seen.add(t); seen.add(neg)
    nv=len(reps); A=np.zeros((N,nv))
    for r,xi in enumerate(allt):
        for j,t in enumerate(reps):
            v=sum(xi[i]*t[i] for i in range(n))%q
            A[r,j]=2*np.cos(2*np.pi*v/q)
    return N,nv,A
N,nv,A=build(5,3); print('C5 n3 nv',nv,flush=True)
C=11
t0=time.time()
res=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,float(C))),
         constraints=[LinearConstraint(A, -float(C), np.inf), LinearConstraint(np.ones((1,nv)), (C*C-C)/2, (C*C-C)/2)],
         options={'time_limit':900})
print('C5 n3 C=11 status',res.status,'success',res.success,'msg',str(res.message)[:150],'time',time.time()-t0,flush=True)
if res.x is not None and res.success: np.save('nt_c5n3_int_witness.npy', np.round(res.x).astype(int))