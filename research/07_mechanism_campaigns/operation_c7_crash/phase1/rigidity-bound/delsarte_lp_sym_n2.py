#!/usr/bin/env python3
"""B2-symmetrized (type) Delsarte LP at n=2 = canonical theta-face difference profile."""
import numpy as np, itertools, json
from scipy.optimize import linprog

q=7
# B2 orbits on Z7^2 differences
def orb(d):
    a,b=d
    return frozenset(((s0*a)%q,(s1*b)%q) for s0 in (1,-1) for s1 in (1,-1)) | frozenset(((s0*b)%q,(s1*a)%q) for s0 in (1,-1) for s1 in (1,-1))
orbs=[]; seen=set()
for a in range(q):
    for b in range(q):
        d=(a,b)
        if d in seen: continue
        O=orb(d); seen|=set(O); orbs.append(O)
print('orbits',len(orbs), [len(o) for o in orbs])
# assign variable to each orbit; representative = min
rep=[min(o) for o in orbs]
idx={}
for i,O in enumerate(orbs):
    for d in O: idx[d]=i
# ball: max(|a|,|b|)<=1
ball=[(a,b) for a in range(q) for b in range(q) if min(a,q-a)<=1 and min(b,q-b)<=1]
print('ball size',len(ball))
# constraints: a_0=1; a_orbit=0 for orbits contained in ball{0}
Aeq=[]; beq=[]
row=np.zeros(len(orbs)); row[idx[(0,0)]]=1; Aeq.append(row); beq.append(1.0)
for i,O in enumerate(orbs):
    if O <= set(ball) and (0,0) not in O:
        row=np.zeros(len(orbs)); row[i]=1; Aeq.append(row); beq.append(0.0)
# objective
mult=np.array([len(o) for o in orbs],float)
obj=-mult
# Fourier constraints for reps of dual orbits
Aub=[]; bub=[]
for xi in [min(o) for o in orbs]:
    row=np.zeros(len(orbs))
    for i,O in enumerate(orbs):
        row[i]=sum(np.cos(2*np.pi*(xi[0]*d[0]+xi[1]*d[1])/q) for d in O)
    Aub.append(-row); bub.append(0.0)
Aub=np.array(Aub); bub=np.array(bub)
r=linprog(obj, A_ub=Aub, b_ub=bub, A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0,None)]*len(orbs), method='highs')
print('LP status',r.status,'value',-r.fun)
a=r.x
print('orbit profiles:')
for i,O in enumerate(orbs):
    if a[i]>1e-9 or len(O)<3:
        print(sorted(O)[0], 'size',len(O),'a=%.6f'%a[i])
print('support size', sum(len(o) for i,o in enumerate(orbs) if a[i]>1e-9))
# epsilon of this law (Fourier mass outside Z)
Z=[xi for xi in itertools.product(range(q),repeat=2) if xi==(0,0) or xi[0] in (3,4) or xi[1] in (3,4)]
nz=[xi for xi in itertools.product(range(q),repeat=2) if xi not in Z]
Nhat={xi: a[idx[xiforxi]] if False else None for xi in []}
def Nfun(xi):
    return a[0]*1.0 + sum(a[idx[d]]*np.cos(2*np.pi*(xi[0]*d[0]+xi[1]*d[1])/q) for d in idx if d!=(0,0))
vals=[Nfun(xi) for xi in nz]
print('max Nhat on nz', max(vals), 'sum nz', sum(vals))
json.dump(dict(value=float(-r.fun), profile={str(sorted(o)[0]):float(a[i]) for i,o in enumerate(orbs)}, support=int(sum(len(o) for i,o in enumerate(orbs) if a[i]>1e-9)), eps_out=float(sum(vals)/(q*q))),
          open('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/delsarte_lp_sym_n2.json','w'), indent=1)
print('saved')
