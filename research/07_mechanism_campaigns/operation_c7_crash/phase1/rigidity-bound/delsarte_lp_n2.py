#!/usr/bin/env python3
"""Delsarte LP at n=2 (theta-face difference law) and comparison with exact optima."""
import numpy as np, itertools, json
from scipy.optimize import linprog

q=7
# difference vectors
diffs=[(a,b) for a in range(q) for b in range(q)]
# symmetrized classes t ~ -t
classes=[]; seen=set()
for d in diffs:
    neg=((-d[0])%q,(-d[1])%q)
    if d in seen: continue
    seen.add(d); seen.add(neg)
    classes.append(d)
print('classes',len(classes))
ci={c:i for i,c in enumerate(classes)}
# Lee ball radius 1: (0,0),(+-1,0),(0,+-1)
ball=set()
for a,b in diffs:
    if min(a,q-a)<=1 and min(b,q-b)<=1: ball.add((a,b))
print('ball size',len(ball))
# objective: sum_t a_t = a_0 + sum over classes multiplicity
mult=np.array([1 if c==(0,0) else 2 for c in classes])
obj=-mult.astype(float)   # maximize
# constraints: a_0=1 ; zero for ball{0}; Fourier nonneg for all xi
Aeq=[]; beq=[]
row=np.zeros(len(classes)); row[0]=1; Aeq.append(row); beq.append(1.0)
for c in classes:
    if c in ball and c!=(0,0):
        row=np.zeros(len(classes)); row[ci[c]]=1; Aeq.append(row); beq.append(0.0)
# Fourier constraints: for xi in Z7^2: sum_classes a_c * (sum_{t in class} cos(2pi xi.t/7)) >=0
# Build using full 49: F(xi)= a0 + 2 sum_{c!=0} a_c cos(2pi xi.c/7)
Aub=[]; bub=[]
for xi in diffs:
    row=np.zeros(len(classes))
    for i,c in enumerate(classes):
        row[i] = 1.0 if c==(0,0) else 2*np.cos(2*np.pi*(xi[0]*c[0]+xi[1]*c[1])/q)
    Aub.append(-row); bub.append(0.0)  # -F <=0
Aub=np.array(Aub); bub=np.array(bub)
bounds=[(0,None)]*len(classes); bounds[0]=(1,1)
r=linprog(obj, A_ub=Aub, b_ub=bub, A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=bounds, method='highs')
print('LP status',r.status, r.message)
print('LP value', -r.fun)
a=np.array(r.x)
print('a classes:')
for i,c in enumerate(classes):
    print(c, round(a[i],6))
# compute Fourier Nhat
Nhat={}
for xi in diffs:
    val=a[0]+2*sum(a[i]*np.cos(2*np.pi*(xi[0]*c[0]+xi[1]*c[1])/q) for i,c in enumerate(classes) if i>0)
    Nhat[xi]=val
print('min Nhat', min(Nhat.values()))
# out-of-Z mass: Z = {0} u {some coord +-3}: for n=2: xi where xi0 in {3,4} or xi1 in {3,4}
Z=[xi for xi in diffs if xi==(0,0) or xi[0] in (3,4) or xi[1] in (3,4)]
nz=[xi for xi in diffs if xi not in Z]
print('Nhat on nz max', max(Nhat[x] for x in nz), 'sum nz', sum(Nhat[x] for x in nz), 'sum all', sum(Nhat.values()))
# save
json.dump(dict(value=float(-r.fun), a={str(classes[i]):float(a[i]) for i in range(len(classes))},
               Nhat={str(k):float(v) for k,v in Nhat.items()}), open('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/delsarte_lp_n2.json','w'))
print('saved')
