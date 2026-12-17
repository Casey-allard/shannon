import itertools, numpy as np
from scipy.optimize import linprog
n=3; N=343
allt=list(itertools.product(range(7),repeat=n))
inB=lambda t: all(x in (0,1,6) for x in t)
D=[t for t in allt if not inB(t)]
reps=[]; seen=set(); rep_idx={}
for t in D:
    if t in seen: continue
    neg=tuple((-x)%7 for x in t); reps.append(t); seen.add(t); seen.add(neg)
    rep_idx[t]=len(reps)-1; rep_idx[neg]=len(reps)-1
nv=len(reps)
A=np.zeros((N,nv))
for r,xi in enumerate(allt):
    for j,t in enumerate(reps):
        v=sum(xi[i]*t[i] for i in range(n))%7
        A[r,j]=2*np.cos(2*np.pi*v/7)
def norm(v):
    for x in v:
        if x%7!=0: return tuple((y*pow(x,-1,7))%7 for y in v)
    return None
lines=set()
for v in itertools.product(range(7),repeat=3):
    if v==(0,0,0): continue
    lines.add(norm(v))
lines=list(lines)
print('lines',len(lines))
subs=[]
for a in lines:
    L=frozenset(tuple((i*a[k])%7 for k in range(3)) for i in range(7))
    subs.append(L)
for a in lines:
    H=frozenset(x for x in allt if sum(x[k]*a[k] for k in range(3))%7==0)
    subs.append(H)
subs=[s for s in set(subs) if len(s)==49]; print('subgroups',len(subs),[len(s) for s in subs][:3])
R=np.zeros((len(subs),nv))
for i,H in enumerate(subs):
    for d in H:
        if d in rep_idx: R[i,rep_idx[d]]+=1
print('R rowsum sample',R.sum(1)[:5], 'min',R.sum(1).min())
# check base LP and min line sum
res=linprog(np.zeros(nv), A_ub=-A, b_ub=np.full(N,34.0), A_eq=np.ones((1,nv)), b_eq=np.array([561.0]), bounds=[(0,34)]*nv, method='highs')
print('base LP',res.status)
ls=34+2*R@res.x; print('line sums',ls.min(),ls.mean(), 'viol count', (ls<166).sum())
# add cuts
A2=np.vstack([-A, -R]); b2=np.concatenate([np.full(N,34.0), -np.full(len(subs),66.0)])
res2=linprog(np.zeros(nv), A_ub=A2, b_ub=b2, A_eq=np.ones((1,nv)), b_eq=np.array([561.0]), bounds=[(0,34)]*nv, method='highs')
print('LP+subgroup cuts',res2.status, (res2.message or '')[:120])
if res2.status==0: print('new min linesum', (34+2*R@res2.x).min())