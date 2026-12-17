import itertools, numpy as np
from scipy.optimize import linprog

n=3; N=343
allt=list(itertools.product(range(7),repeat=n))
inB=lambda t: all(x in (0,1,6) for x in t)
D=[t for t in allt if not inB(t)]
reps=[]; seen=set()
for t in D:
    if t in seen: continue
    neg=tuple((-x)%7 for x in t); reps.append(t); seen.add(t); seen.add(neg)
nv=len(reps)
A=np.zeros((N,nv))
for r,xi in enumerate(allt):
    for j,t in enumerate(reps):
        v=sum(xi[i]*t[i] for i in range(n))%7
        A[r,j]=2*np.cos(2*np.pi*v/7)
# Delsarte LP in p-form: variables p over ALL D (316) -> use p-form LP from before to get optimum
# Instead: get an LP point at C=34 by solving LP with random objective inside the feasible polytope
C=34
for trial in range(3):
    c=np.random.default_rng(trial).normal(size=nv)
    r=linprog(-c, A_ub=-A, b_ub=np.full(N,float(C)), A_eq=np.ones((1,nv)), b_eq=np.array([(C*C-C)/2],float), bounds=[(0,C)]*nv, method='highs')
    x=r.x
    print('trial',trial,'obj',-r.fun,'fracmax',np.abs(x-np.round(x)).max(),'frac<0.01',(np.abs(x-np.round(x))<0.01).sum())
    print(' x', np.round(x,2))
    xr=np.round(x); print(' sum',xr.sum(),' minhat', (C+A@xr).min())
    # local repair: greedy unit moves minimizing violation
    def viol(v): return np.maximum(0, -(C + A@v)).sum() + 100*abs(v.sum()-561)
    v=xr.copy(); vv=viol(v); print(' viol',vv)
    improved=True; it=0
    while it<2000:
        it+=1; best=None; bv=vv
        # consider +-1 moves
        for j in range(nv):
            for dl in (1,-1):
                v[j]+=dl
                if v[j]<0 or v[j]>C: v[j]-=dl; continue
                w=viol(v); v[j]-=dl
                if w<bv: bv=w; best=(j,dl)
        if best is None: break
        v[best[0]]+=best[1]; vv=bv
    print(' after local', vv, 'sum',v.sum(),'minhat',(C+A@v).min())
    if vv==0: np.save('il2_2pt_34_int_witness.npy',v); print('FOUND')