import sys, numpy as np, itertools
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts')
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
eng=C7FFTWedderburnEngine(3)
N=343; pows=np.array([49,7,1]); coords=eng.coords; bn=eng.bn_v; vmin=eng.v_bn_min
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/round6/archive_synth/il_n3_y.npy'); c=343*y
# k2: allowed = vmin values from d not all coords in {0,1,6}
allowed=set()
for d in range(1,N):
    cd=coords[d];
    if all(min(int(x),7-int(x))<=1 for x in cd): continue
    allowed.add(int(vmin[d]))
allowed=sorted(allowed); print('n allowed k2 types',len(allowed), allowed)
k2idx={k:1+i for i,k in enumerate(allowed)}
w2=np.zeros(eng.n_vars)
for d in range(1,N):
    cd=coords[d]
    if all(min(int(x),7-int(x))<=1 for x in cd): continue
    w2[k2idx[int(vmin[d])]]+=0.5
print('w2', w2[1:17].astype(int), 'sum', w2.sum())
print('sum w2 c2 =', w2@c, 'c1^2', c[0]**2, 'c1(c1-1)', c[0]*(c[0]-1))
# k3: IS triples
def isnb(a,b):  # a,b coords arrays; non-neighbor or equal
    return bool(np.any(np.minimum((a-b)%7,(b-a)%7)>=2) or np.all(a==b))
def canon3_1(d1,d2):
    c0=np.zeros(3,dtype=int); c1=coords[d1].astype(int); c2=coords[d2].astype(int)
    best=None
    for (ca,cb,cc) in [(c0,c1,c2),(c1,c0,c2),(c2,c0,c1)]:
        da=((cb-ca)%7)@pows; db=((cc-ca)%7)@pows
        for g in range(bn.shape[0]):
            xa=int(bn[g,da]); xb=int(bn[g,db]); lo=min(xa,xb); hi=max(xa,xb); cand=(lo<<12)|hi
            if best is None or cand<best: best=cand
    return best
cnt={}; tot=0
for d1 in range(1,N):
    c1=coords[d1]
    if np.any(np.minimum(c1,7-c1)>=2) is False: continue
    for d2 in range(1,N):
        if d2==d1: continue
        c2=coords[d2]
        if not np.any(np.minimum(c2,7-c2)>=2): continue
        d3=((c2-c1)%7)@pows
        c3=coords[d3]
        if not np.any(np.minimum(c3,7-c3)>=2): continue
        k=canon3_1(d1,d2); cnt[k]=cnt.get(k,0)+1; tot+=1
print('IS anchored ordered triples', tot, 'n keys', len(cnt))
keys=sorted(cnt); w3=np.zeros(eng.n_vars)
for i,k in enumerate(keys): w3[17+i]=cnt[k]/6.0
print('w3 sum', w3.sum(), 'expected', tot/6)
print('sum w3 c3 =', w3@c, 'C(34,3)=',34*33*32/6, 'C(c1,3)', c[0]*(c[0]-1)*(c[0]-2)/6)
print('nonzero w3', (w3>0).sum())
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/w3.npy', w3)
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/w2.npy', w2)
# also check e.g. sum weighted over k4 unknown.