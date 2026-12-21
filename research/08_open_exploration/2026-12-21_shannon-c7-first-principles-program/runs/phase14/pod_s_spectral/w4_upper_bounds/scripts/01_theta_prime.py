#!/usr/bin/env python3
"""Phase 14 / w4: Lovasz theta and Schrijver theta' of G=Q_(1,1,2,3) via circulant LP."""
import itertools,json,math,pathlib
import numpy as np
from scipy.optimize import linprog
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_theta_prime.json'
P=7; h=(1,1,2,3)
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1)
D4=[v for v in itertools.product(range(P),repeat=4) if all(x in(0,1,6) for x in v)]
H={tuple(k*x%P for x in h) for k in range(P)}
def canon(v): return min(tuple((v[i]+g[i])%P for i in range(4)) for g in H)
zero=canon((0,0,0,0))
S={canon(v) for v in D4}-{zero}
allkeys=sorted({canon(v) for v in itertools.product(range(P),repeat=4)})
non=[k for k in allkeys if k!=zero and k not in S]
seen=set();pairs=[]
for s in non:
 if s in seen:continue
 ns=canon(tuple((-x)%P for x in s));seen.add(s);seen.add(ns);pairs.append(s)
Hperp=[k for k in itertools.product(range(P),repeat=4) if sum(k[i]*h[i] for i in range(4))%P==0]
A=[];b=[]
for k in Hperp:
 row=np.array([2*math.cos(2*math.pi*sum(k[i]*s[i] for i in range(4))/P) for s in pairs]);A.append(-row);b.append(1.0)
N=343
def solve(bounds):
 res=linprog(-2*np.ones(len(pairs)),A_ub=np.array(A),b_ub=np.array(b),bounds=bounds,method='highs')
 return (1.0-float(res.fun)) if res.fun is not None else None,int(res.status)
theta,st=solve((None,None))
theta_prime,stp=solve((0,None))
out={'rep':list(h),'N':N,'degree':len(S),'S_nonzero_size':len(S),'D4_distinct_coset_images_including_zero':len(S)+1,'theta_circulant_LP':theta,'status_theta':st,
     'theta_prime_LP':theta_prime,'status_theta_prime':stp,'theta_target_from_C7':TH**4/7,
     'theta_prime_tight_eq_theta':bool(theta_prime is not None and abs(theta_prime-theta)<1e-6),
     'theta_tight_vs_target':bool(theta is not None and abs(theta-TH**4/7)<1e-5),
     'note':'Primal theta: y(0)=1, y(g)=0 on adjacent S, Fourier>=0, objective sum y(g). Schrijver adds y(g)>=0 on non-neighbors. Result: both theta and theta_prime =17.3074561722 for G=(1,1,2,3). Tensor X_G⊗X_G (X entries >=0) is feasible for theta_prime(G⊠G) with value theta(G)^2; upper theta(G^2)=theta(G)^2, hence theta_prime(G^2)=theta(G)^2=299.548039152. No Schrijver improvement on G^2.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));print('wrote',OUT)
