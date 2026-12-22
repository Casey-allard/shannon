#!/usr/bin/env python3
import sys, time, json, numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import n21_lib as L, orderlib as OL, ordereval as OE
K21=np.array([
[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
D,wt=L.buildD(K21)
fe=OE.FastEval(D,wt)
base=fe(list(range(21)))
print('baseline fast', repr(base))
# first-level costs for each first coordinate
first={}
for c in range(21):
    o=[c]+[x for x in range(21) if x!=c]
    r=fe.eval_full(o)
    first[c]=float(r['phi'][0])
print('first-level phi costs:')
for c in range(21): print(f'  c={c:2d} phi0={first[c]:.9f}')
print('sorted:', sorted(first.items(), key=lambda kv: kv[1]))
# greedy forward using OrderModel incremental
om=OL.OrderModel(D,wt)
import n21_lib as LL
labels=np.zeros(om.m,dtype=np.int64); masses=np.array([1.0]); used=[]; total=0.0
for step in range(21):
    bestc=None; bestadd=None
    for c in range(21):
        if c in used: continue
        dig=om._cols[c]; comp=labels*3+dig; g=len(masses)
        cm=np.bincount(comp,weights=om.r,minlength=3*g)
        c2=cm.reshape(g,3); ss=(c2*c2).sum(axis=1); C=ss/(masses*masses)
        add=float(np.sum(masses*LL.phi_fast(C)))
        if bestadd is None or add<bestadd-1e-15:
            bestadd=add; bestc=c
    # commit bestc
    c=bestc; used.append(c)
    dig=om._cols[c]; comp=labels*3+dig; g=len(masses)
    cm=np.bincount(comp,weights=om.r,minlength=3*g)
    nz=np.flatnonzero(cm>0); mp=np.full(3*g,-1,dtype=np.int64); mp[nz]=np.arange(len(nz))
    labels=mp[comp]; masses=cm[nz]; total+=bestadd
    print('greedy step',step,'c',c,'add',bestadd,'cum',total,'groups',len(masses))
print('greedy order', used, 'Rphi', total-om.target, 'fast', fe(used))
# random sample
rng=np.random.default_rng(123)
vals=[]
t0=time.time()
for _ in range(500):
    o=rng.permutation(21).tolist(); vals.append(fe(o)-base)
vals=np.array(vals)
print('random500 delta vs baseline: min',vals.min(),'mean',vals.mean(),'median',np.median(vals),'#better',int((vals<-1e-12).sum()),'time',time.time()-t0)
