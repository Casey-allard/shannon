
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=3
od=S.orbit_data(n); print('ntri',od['ntri'],'nr2',od['nr2'],'nvar',od['nvar'],'neq',len(od['eqs']))
blocks=S.build_blocks(n,od,verbose=False)
isoX,_=S.load_iso(n,'X0'); isoA,_=S.load_iso(n,'A')
V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n; A=od['A']
# use classical independent set = {0,2,4}^3
Sset=[(a,b,c) for a in (0,2,4) for b in (0,2,4) for c in (0,2,4)]
Sset=set(Sset); print('size',len(Sset))
els=[(p,s) for p in itertools.permutations(range(n)) for s in itertools.product([1,-1], repeat=n)]
def act(g,x):
    p,s=g; return tuple((s[i]*x[p[i]])%7 for i in range(n))
# brute moments averaged:
# rho2avg(d)=avg_g (1/343)|S ∩ (S - gd)| ; Mavg(x,y)=avg_g (1/343)|{t: t,t+gx,t+gy in S}|
from collections import defaultdict
# precompute for speed: counts via indicator array
ind=np.zeros((7,7,7),dtype=np.int8)
for p in Sset: ind[p]=1
def avg_rho2(d):
    tot=0
    for g in els:
        gd=act(g,d)
        # count t with ind[t] ind[t+gd]
        i1=ind; i2=np.roll(ind, shift=tuple((-c)%7 for c in gd), axis=(0,1,2))
        tot+=int((i1*i2).sum())
    return tot/(len(els)*343.0)
def avg_M(x,y):
    tot=0
    for g in els:
        gx=act(g,x); gy=act(g,y)
        i2=np.roll(ind, shift=tuple((-c)%7 for c in gx), axis=(0,1,2)); i3=np.roll(ind, shift=tuple((-c)%7 for c in gy), axis=(0,1,2))
        tot+=int((ind*i2*i3).sum())
    return tot/(len(els)*343.0)
# use orbit reps for x: need rho2avg for each orbit rep & Mavg for triple reps
x=np.zeros(od['nvar']); x[0]=len(Sset)/343.0
for v in range(1,1+od['nr2']): x[v]=avg_rho2(V[od['ds_of_var'][v][0]])
for v in range(od['ntri']): x[1+od['nr2']+v]=avg_M(A[int(od['rx'][v])], A[int(od['ry'][v])])
print('eq max', max(abs(x[a]-x[b]) for a,b in od['eqs']) if od['eqs'] else None)
# block psd check: min eig
mine=1e9
for bl in blocks:
    val=bl['bconst']+bl['B']@x
    mm=bl['m']; Bm=np.zeros((mm,mm))
    for kk,(i,j) in enumerate(S.svec_pairs(mm)):
        if i==j: Bm[i,i]=val[kk]
        else: Bm[i,j]=Bm[j,i]=val[kk]/np.sqrt(2)
    ev=np.linalg.eigvalsh(Bm).min(); mine=min(mine,ev)
    if ev < -1e-8: print('NEG block',bl['kind'],bl['lam'],mm,ev)
print('global block min eig',mine)
