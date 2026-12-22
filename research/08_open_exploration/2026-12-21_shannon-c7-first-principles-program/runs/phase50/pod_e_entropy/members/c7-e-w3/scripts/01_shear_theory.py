#!/usr/bin/env python3
"""Phase 50 (c7-e-w3): 343 shear structure theory; D-profile over all linear shear classes for C1 n9 base; order/Rphi/D141 relation."""
import itertools,json,math
from pathlib import Path
from collections import Counter
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u)
K9=np.array([[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],dtype=int)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16); wt9=np.sum(D9!=0,axis=1); W9=u**wt9
syn=(D9.astype(int)@K9.T)%7
by={}
for i,row in enumerate(syn): by.setdefault(tuple(int(x) for x in row),[]).append(i)
idx0=np.array(by.get((0,0,0),[]),dtype=int)
v=np.array([1,1,6],dtype=int); wtv=3
# D3 cap Lperp for L=(1,2,3) = {0,+-v}
D3=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=int); B3=D3[(D3@np.array([1,2,3]))%7==0]
print("D9zero",len(idx0),"B3",B3.tolist())
sizes=[]; Zs=[]; bestD=None; worstD=None
for s in itertools.product(range(7),repeat=3):
    neg=np.array(by.get(tuple((-x)%7 for x in s),[]),dtype=int); pos=np.array(by.get(s,[]),dtype=int)
    sizes.append(len(idx0)+len(neg)+len(pos))
    Z=float(W9[idx0].sum())+float(W9[neg].sum()*(u**3))+float(W9[pos].sum()*(u**3)); Zs.append(Z)
    if bestD is None or sizes[-1]<bestD[0]:bestD=(sizes[-1],s)
    if worstD is None or sizes[-1]>worstD[0]:worstD=(sizes[-1],s)
print("D size min/max",min(sizes),max(sizes),"hist",dict(sorted(Counter(sizes).items())),"best",bestD,"worst",worstD,"Z range",min(Zs),max(Zs))
out=dict(construction=dict(base=K9.tolist(),L=[1,2,3],v=v.tolist(),B3=B3.tolist(),D9zero=len(idx0),D9total=len(D9)),
         D_sizes=dict(min=min(sizes),max=max(sizes),hist=dict(sorted(Counter(sizes).items())),best=bestD,worst=worstD,Zmin=min(Zs),Zmax=max(Zs),n=343),
         theory=dict(why343="K12 is a shear extension of n9 hitting plane K9 by hitting line L=(1,2,3): K12={(v,phi(v)):v in K9}+{(0,tL)} with linear phi:K9->F7^3. First-block K9 is itself hitting, so any nonzero v in K9 hits in first9 coordinates regardless of phi; v=0 part tL hits because L=(1,2,3) has every nonzero multiple in{3,4}^3. Thus ANY linear phi gives rank4 hitting K12. D3=Lperp cap{0,+-1}^3 = {0,+-v}, v=(1,1,6) with L.v=1+2+18=21=0. For d3=0, conditions K9 d9=0 -> D9zero (dim? size); for d3=+-v, K9 d9=+-K9-syndrome needed = -phi(v) etc. The D12 offset multiset depends on phi only through the three scalar evaluations on the basis / functional values s_i=phi_i.v (or the K9-syndrome shift s=phi(v)-type), i.e. 3 F7 parameters =>7^3=343 shear classes. General phi in Hom(K9,F7^3) has7^9 choices, but D/R values collapse to343 syndrome-shift classes; representative scan fixes phi columns to s_i e1. So 343 is |F7^3|=7^3 from dim K9=3 quotient/dual, not |K9|=343 accidentally; it is forced by upper-block shear modulo line.",
                     order="Shear changes K9->K12/D offsets; coordinate permutations preserve D/Z/weights/Ea/target/Cfull/Rfull/H-L but not sequential R2/Rphi/RJ. Different order of same sheared plane can lower Rphi (D141 optimized order .569253308209 vs prior .573899143626, drop .004646); order optimization does not change D (141) or invariants. Shear and order are independent levers: 343 shears vary D/D weights; S12 orders vary collision sequence for fixed D. Relation n12 record .569253 is D141 shear plane + optimized order, not a new D or a necessarily global min; number of all shear+order combos=343*12! huge; sampled only.",
                     rphi="Rphi=sum Ephi(C_i)-target. Shear changes D multiset, Z,E[a],target,Cfull and sequential kernels; target=E[a] ln1/u. Larger/smaller D no monotonic bound; D-range computed for C1: min..max over343; Rphi positive baseline; no proof lower bound. Drop mechanism: shear can create smaller D/more deterministic tail/high collision states and/or lower target while keeping sequential phi contributions; order can then delay/rearrange collisions. D141 record has Rphi .569253 positive > n9 .429683; no proof any shear/order reaches n9 or Rphi<=0; all sampled remain positive. No overclaim."))
with open(OUT/"01_shear_theory.json","w") as f:json.dump(out,f,indent=1)
