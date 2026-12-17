import itertools, math, numpy as np
from scipy.spatial import ConvexHull
from scipy.optimize import linprog
import pickle

V=list(itertools.product(range(7),repeat=2)); Dreps=[]
for d in V:
    if d==(0,0): continue
    nd=tuple((-x)%7 for x in d)
    if d<nd: Dreps.append(d)
Dset=set(tuple(x%7 for x in dd) for dd in itertools.product([-1,0,1],repeat=2) if dd!=(0,0))
Dr=[j for j,d in enumerate(Dreps) if d in Dset]
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
def cosrow(xi): return np.array([2*math.cos(2*math.pi*(xi[0]*d[0]+xi[1]*d[1])/7) for d in Dreps])
zeta=np.exp(2j*np.pi/7)
def comps(M,p=7):
    def rec(rem,k,pref):
        if k==1: yield tuple(pref+[rem]); return
        for a in range(rem+1): yield from rec(rem-a,k-1,pref+[a])
    yield from rec(M,p,[])
def triples_num(M):
    S=set()
    for nn in comps(M):
        vals=tuple(round(abs(sum(nn[a]*zeta**((k*a)%7) for a in range(7)))**2,9) for k in (1,2,4))
        S.add(vals)
    return np.array(sorted(S))
M=11
T=triples_num(M); hull=ConvexHull(T); eq=hull.equations
tr=[]
for xi in reps:
    for k in (1,2,4): tr.append(cosrow(tuple((k*a)%7 for a in xi)))
tr=np.array(tr)
aub=[];bub=[]
for i in range(8):
    for f in eq:
        aub.append(M*(f[:3] @ tr[3*i:3*i+3])); bub.append(-f[3]-M*f[:3].sum())
aub=np.array(aub); bub=np.array(bub)
aeq=np.zeros((5,24)); beq=np.zeros(5)
for r,j in enumerate(Dr): aeq[r,j]=1
aeq[4,:]=2.0; beq[4]=M-1
# t-LP: min t s.t. aub a - t <= bub ; aeq a = beq ; 0<=a<=1 ; t free
c=np.zeros(25); c[24]=1
A=np.hstack([aub, -np.ones((len(aub),1))])
Aeq2=np.hstack([aeq,np.zeros((5,1))])
res=linprog(c,A_ub=A,b_ub=bub,A_eq=Aeq2,b_eq=beq,bounds=[(0,1)]*24+[(None,None)],method='highs')
print("t*",res.fun, res.status)
print("ineqlin marginals?", hasattr(res,'ineqlin'), res.ineqlin.marginals[:5] if hasattr(res,'ineqlin') else None)
y=res.ineqlin.marginals
lam=res.eqlin.marginals
print("y min",y.min()," y sum",y.sum()," lam",lam)
# verify dual: for any feasible a (aeq a=beq), sum y_j (aub_j a - bub_j) <= t
# gradient wrt a: y@aub + lam@aeq = 0 ?
print("grad a norm",np.abs(y@aub + lam@aeq).max(), " t coeff", y@np.ones(len(y)))
print("dual obj", y@bub + lam@beq)
# give a rounded integer-ish certificate? print largest few y
idx=np.argsort(-y)[:10]
for i in idx: print(i,y[i])
np.savez("convt_farkas.npz",y=y,lam=lam,aub=aub,bub=bub,aeq=aeq,beq=beq)
