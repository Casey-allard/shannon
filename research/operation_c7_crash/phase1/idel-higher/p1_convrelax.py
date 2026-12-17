import itertools, math, numpy as np
from scipy.spatial import ConvexHull
from scipy.optimize import linprog
from collections import defaultdict

zeta=np.exp(2j*np.pi/7)
def comps(M,p=7):
    def rec(rem,k,pref):
        if k==1: yield tuple(pref+[rem]); return
        for a in range(rem+1): yield from rec(rem-a,k-1,pref+[a])
    yield from rec(M,p,[])
def triples_num(M):
    S=set()
    for nn in comps(M):
        z=sum(nn[a]*zeta**a for a in range(7))
        vals=tuple(round(abs(sum(nn[a]*zeta**((k*a)%7) for a in range(7)))**2,9) for k in (1,2,4))
        S.add(vals)
    return np.array(sorted(S))

V=list(itertools.product(range(7),repeat=2)); Dreps=[]
for d in V:
    if d==(0,0): continue
    nd=tuple((-x)%7 for x in d)
    if d<nd: Dreps.append(d)
Dset=set(tuple(x%7 for x in dd) for dd in itertools.product([-1,0,1],repeat=2) if dd!=(0,0))
Dr=[j for j,d in enumerate(Dreps) if d in Dset]
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]

def cosrow(xi):
    return np.array([2*math.cos(2*math.pi*(xi[0]*d[0]+xi[1]*d[1])/7) for d in Dreps])

def build(M):
    T=triples_num(M); hull=ConvexHull(T); eq=hull.equations
    triple_rows=[]
    for xi in reps:
        for k in (1,2,4):
            triple_rows.append(cosrow(tuple((k*a)%7 for a in xi)))
    triple_rows=np.array(triple_rows)
    aub=[]; bub=[]
    for i in range(8):
        for f in eq:
            row=M*(f[:3] @ triple_rows[3*i:3*i+3])
            aub.append(row); bub.append(-f[3]-M*f[:3].sum())
    aeq=np.zeros((len(Dr)+1,24)); beq=np.zeros(len(Dr)+1)
    for r,j in enumerate(Dr): aeq[r,j]=1
    aeq[len(Dr),:]=2.0; beq[len(Dr)]=M-1
    return T,hull,eq,aub,bub,aeq,beq

for M in (11,10):
    T,hull,eq,aub,bub,aeq,beq=build(M)
    res=linprog(np.zeros(24),A_ub=np.array(aub),b_ub=np.array(bub),A_eq=aeq,b_eq=beq,bounds=[(0,1)]*24,method="highs")
    print("M=",M,"conv(T) LP status",res.status,res.message[:60])
    if res.success: print("  feasible a:",np.round(res.x,5))
    # margin: max t s.t. hull inequality slack >= -t : min t with rows <= t
    c=np.zeros(25); c[24]=1
    A=np.hstack([np.array(aub),-np.ones((len(aub),1))])
    res2=linprog(c,A_ub=A,b_ub=np.array(bub),A_eq=np.hstack([aeq,np.zeros((aeq.shape[0],1))]),b_eq=beq,bounds=[(0,1)]*24+[(None,None)],method="highs")
    print("  min max-violation t* =",res2.fun if res2.success else res2.message)
