#!/usr/bin/env python3
"""2-point (Delsarte) integrality test at n=3 for a target size C.
Variables: for one representative t of each pair {t,-t} in Z_7^3 \ B,
N_t = # ordered pairs (x,y) in C^2 with y-x = t (= the value for -t).
(sum over reps = (C^2-C)/2).  Constraints: N_t integer, 0<=N_t<=C; and
Fourier nonnegativity  C + 2*sum_t N_t cos(2 pi xi.t / 7) >= 0 for all xi.
"""
import itertools, json, time, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog

n=3; N=343
allt=list(itertools.product(range(7),repeat=n))
inB=lambda t: all(x in (0,1,6) for x in t)
D=[t for t in allt if not inB(t)]
Dset=set(D)
reps=[]; seen=set()
for t in D:
    if t in seen: continue
    neg=tuple((-x)%7 for x in t); reps.append(t); seen.add(t); seen.add(neg)
nv=len(reps)
print('nv reps', nv, flush=True)

# Fourier matrix over reps: A[xi,j] = 2 cos(2pi xi.t_j/7)
A=np.zeros((N,nv))
for r,xi in enumerate(allt):
    for j,t in enumerate(reps):
        v=sum(xi[i]*t[i] for i in range(n))%7
        A[r,j]=2*np.cos(2*np.pi*v/7)

def lp_feas(C):
    res=linprog(np.zeros(nv), A_ub=-A, b_ub=np.full(N,float(C)),
                A_eq=np.ones((1,nv)), b_eq=np.array([(C*C-C)/2],float),
                bounds=[(0,C)]*nv, method='highs')
    print('LP C=',C,'status',res.status,' ',res.message.splitlines()[0] if res.message else '' , flush=True)
    return res

t0=time.time()
for C in [34,35,36]:
    lp_feas(C)

for C in [34, 33]:
    cons=[LinearConstraint(A, -float(C), np.inf),
          LinearConstraint(np.ones((1,nv)), (C*C-C)/2, (C*C-C)/2)]
    res=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,float(C))),
             constraints=cons, options={'time_limit':240,'disp':False})
    print('MILP C=',C,'status',res.status,'success',res.success,'message',str(res.message)[:200],'time',time.time()-t0, flush=True)
    if res.x is not None and res.success:
        x=np.round(res.x).astype(int)
        print('sum',x.sum(),'max',x.max(),'nonzero',(x>0).sum())
        np.save('il2_2pt_34_N.npy', x)
        json.dump({'C':C,'N_reps_int':x.tolist(),'reps':reps}, open('il2_2pt_34_witness.json','w'))
