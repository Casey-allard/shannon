#!/usr/bin/env python3
"""Quick check: does the clique-LP optimum x* violate odd-cycle inequalities? Sample 5-cycles."""
import numpy as np, itertools, random
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
x=np.load(R+'/results/cliquelp_K6_x.npy')
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); n=len(P)
D=np.abs(P[:,None,:]-P[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
NB=[np.nonzero(A[i])[0] for i in range(n)]
rng=np.random.default_rng(1); viol=0; tested=0; bestv=-9; bestc=None
for it in range(200000):
    v=int(rng.integers(n))
    if len(NB[v])<2: continue
    a=int(rng.choice(NB[v])); d=int(rng.choice(NB[v]))
    if a==d or A[a,d]: continue
    bs=[u for u in NB[a] if u!=v and not A[u,v]]
    ds=[u for u in NB[d] if u!=v and not A[u,v]]
    if not bs or not ds: continue
    b=int(rng.choice(bs)); c=int(rng.choice(ds))
    if b==c or not A[b,c]: continue
    cyc=[v,a,b,c,d]; tested+=1
    val=x[cyc].sum()-2
    if val>1e-9: viol+=1
    if val>bestv: bestv=val; bestc=cyc
print('tested',tested,'violated',viol,'best violation',bestv,bestc)
if bestc is not None: print('x vals', x[bestc])