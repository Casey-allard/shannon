
import itertools, numpy as np
from scipy.optimize import linprog
from fractions import Fraction

V=[(i,j) for i in range(7) for j in range(7)]
z=np.exp(2j*np.pi/7)
D=[tuple(k%7 for k in d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0)]
idx={v:i for i,v in enumerate(V)}
def neg(v): return ((-v[0])%7,(-v[1])%7)
pairs=[]; seen=set()
for d in V:
    if d in seen: continue
    o={d,neg(d)}; seen|=o; pairs.append(min(o))
pidx={d:i for i,d in enumerate(pairs)}
nk=len(pairs)
Aeq=[];beq=[]
r=np.zeros(nk); r[0]=1; Aeq.append(r); beq.append(1.0)
for d in sorted(D):
    if d==neg(d): continue
    r=np.zeros(nk); r[pidx[min(d,neg(d))]]=1; Aeq.append(r); beq.append(0.0)
Aeq=np.array(Aeq);beq=np.array(beq)
Aub=[];bub=[]
for xi in V:
    r=np.zeros(nk); r[0]=1.0
    for i,p in enumerate(pairs[1:],1): r[i]=2*np.cos(2*np.pi*(xi[0]*p[0]+xi[1]*p[1])/7)
    Aub.append(-r); bub.append(0.)
Aub=np.array(Aub);bub=np.array(bub)
c=np.zeros(nk); c[0]=1.0
for i,p in enumerate(pairs[1:],1): c[i]=2.0

# constraint sum(a)=11
A2=np.vstack([Aeq,c]); b2=np.r_[beq,11.0]
rng=np.random.default_rng(42); pts=[]; objs=[]
for k in range(80):
    obj=rng.normal(size=nk)
    rr=linprog(-obj,A_ub=Aub,b_ub=bub,A_eq=A2,b_eq=b2,bounds=[(0,None)]*nk,method='highs')
    if rr.success: pts.append(rr.x); objs.append(obj)
P=np.array(pts)
print('samples',len(P),'affine rank',np.linalg.matrix_rank(P-P.mean(0),tol=1e-6))
print('zeros per point (min,max):',min((p<1e-9).sum() for p in P), max((p<1e-9).sum() for p in P))
print('number of distinct vertices',len(np.unique(np.round(P,6),axis=0)))
# evaluate alpha for one sample
for si in [0,1,2]:
    a=P[si]
    afull=np.array([a[pidx[min(d,neg(d))]] for d in V])
    alpha=M@afull if False else None
    alpha=np.array([sum(afull[idx[d]]*z**(xi[0]*d[0]+xi[1]*d[1]) for d in V) for xi in V])
    print('sample',si,'max imag',np.abs(alpha.imag).max())
    # print alpha for the 8 projective class reps
    reps=[]; seen=set()
    for xi in V:
        if xi==(0,0) or xi in seen: continue
        orb={tuple((k*a0)%7 for a0 in xi) for k in range(1,7)}; seen|=orb; reps.append(xi)
    print(' reps',reps)
    print(' alpha reps', np.round(alpha[[V.index(r) for r in reps]].real,6))
    print(' a nonzero count', (a>1e-9).sum())
