import itertools, numpy as np, time
n=3; N=343
allt=list(itertools.product(range(7),repeat=n))
inB=lambda t: all(x in (0,1,6) for x in t)
D=[t for t in allt if not inB(t)]
reps=[]; seen=set()
for t in D:
    if t in seen: continue
    neg=tuple((-x)%7 for x in t); reps.append(t); seen.add(t); seen.add(neg)
nv=len(reps); C=34; TARGET=(C*C-C)//2
A=np.zeros((N,nv))
for r,xi in enumerate(allt):
    for j,t in enumerate(reps):
        v=sum(xi[i]*t[i] for i in range(n))%7
        A[r,j]=2*np.cos(2*np.pi*v/7)
rng=np.random.default_rng(12345)
def viol(v):
    w=C+A@v
    return float(np.maximum(0,-w).sum())
# initial: LP rounding attempt then SA
from scipy.optimize import linprog
r=linprog(np.zeros(nv), A_ub=-A, b_ub=np.full(N,float(C)), A_eq=np.ones((1,nv)), b_eq=np.array([float(TARGET)]), bounds=[(0,C)]*nv, method='highs')
x=r.x
v=np.round(x).astype(int)
# fix sum
while v.sum()!=TARGET:
    if v.sum()<TARGET: v[rng.integers(nv)]+=1
    else:
        j=rng.integers(nv)
        if v[j]>0: v[j]-=1
vv=viol(v)
print('start viol',vv,'sum',v.sum())
best=vv; T0=5.0; t0=time.time(); it=0; acc=0
while time.time()-t0<90:
    it+=1
    i,j=rng.integers(nv,size=2)
    if i==j: continue
    if v[j]<=0 or v[i]>=C: continue
    v[i]+=1; v[j]-=1
    w=viol(v)
    T=max(0.05, T0*(1-(time.time()-t0)/90))
    if w<=vv or rng.random()<np.exp((vv-w)/T):
        vv=w; acc+=1
        if w<best: best=w; print('it',it,'best',best,'t',time.time()-t0, flush=True)
    else:
        v[i]-=1; v[j]+=1
print('done it',it,'best',best,'acc',acc,'sum',v.sum(), 'minhat', (C+A@v).min())
if best<=0: np.save('il2_2pt_34_int_witness_sa.npy',v); print('FOUND')